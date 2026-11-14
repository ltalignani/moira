"""Callable-site masks derived from an all-sites VCF, in streaming.

A site is callable for a set of samples when the fraction of called genotypes
is >= min_called_fraction, the mean depth over the samples lies within
[depth_min_factor, depth_max_factor] x the genome-wide median of site mean
depth (over sites with depth > 0), and FILTER is PASS or missing. One mask per
group and one global mask, stored per chromosome as an indexed BED of callable
intervals (0-based, half-open). `load_bool_array` rebuilds the per-site
boolean array; the BED itself filters a VCF (`bcftools view -T`).
"""
from __future__ import annotations

import argparse
import gzip
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

from .analyses import ANALYSES
from .inputcheck import index_counts

DEFAULTS = {"min_called_fraction": 0.9, "depth_min_factor": 0.5,
            "depth_max_factor": 2.0, "require_pass": True}
BIN = 0.1          # depth histogram resolution
MAX_BINS = 20000   # depths above 2000x share the last bin
CHUNK = 50_000


def thresholds(cfg: dict) -> dict:
    return {**DEFAULTS, **cfg.get("mask", {})}


def use_mask(cfg: dict, analysis: str) -> bool:
    """Masks apply to every analysis unless `params.<analysis>.use_mask: false`."""
    return bool((cfg.get("params", {}).get(analysis, {}) or {}).get("use_mask", True))


def mask_dir(cfg: dict) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "prep" / "mask"


def mask_bed(cfg: dict, mask: str, chrom: str) -> Path:
    """Path of a mask file; `mask` is 'global' or a group name."""
    sub = Path("global") if mask == "global" else Path("groups") / mask
    return mask_dir(cfg) / sub / f"{chrom}.callable.bed.gz"


def mask_path(cfg: dict, analysis: str, chrom: str, group: str | None = None) -> Path | None:
    """Mask an analysis must use for a chromosome (None when switched off)."""
    if not use_mask(cfg, analysis):
        return None
    scope = ANALYSES[analysis].get("mask_scope")
    if scope is None:
        return None
    if scope == "group":
        if group is None:
            raise ValueError(f"{analysis} uses a per-group mask: a group is required")
        return mask_bed(cfg, group, chrom)
    return mask_bed(cfg, "global", chrom)


def load_bool_array(bed_gz: Path, length: int, chrom: str | None = None) -> np.ndarray:
    """Boolean per-site array (True = callable) rebuilt from the interval file."""
    arr = np.zeros(length, dtype=bool)
    with gzip.open(bed_gz, "rt") as fh:
        for line in fh:
            c, a, b = line.rstrip("\n").split("\t")[:3]
            if chrom is None or c == chrom:
                arr[int(a):int(b)] = True
    return arr


def _intervals(flag: np.ndarray) -> list[tuple[int, int]]:
    padded = np.concatenate(([False], flag, [False])).astype(np.int8)
    edges = np.flatnonzero(np.diff(padded))
    return list(zip(edges[::2].tolist(), edges[1::2].tolist()))


def _write_bed(path: Path, chrom: str, flag: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    plain = path.with_suffix("")  # drop .gz
    with open(plain, "w") as fh:
        for a, b in _intervals(flag):
            fh.write(f"{chrom}\t{a}\t{b}\n")
    with open(path, "wb") as out:
        subprocess.run(["bgzip", "-c", str(plain)], check=True, stdout=out)
    plain.unlink()
    subprocess.run(["tabix", "-f", "-p", "bed", str(path)], check=True)


def _external_array(ext: str | None, chrom: str, length: int) -> np.ndarray | None:
    if not ext:
        return None
    opener = gzip.open if str(ext).endswith(".gz") else open
    arr = np.zeros(length, dtype=bool)
    with opener(ext, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            c, a, b = line.split("\t")[:3]
            if c == chrom:
                arr[int(a):int(b)] = True
    return arr


def _chunks(vcf: Path, chrom: str):
    """Yield (pos, filter, missing[n,S], depth[n,S]) in streaming chunks."""
    cmd = ["bcftools", "query", "-r", chrom, "-f", "%POS\t%FILTER[\t%GT\t%DP]\n", str(vcf)]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    buf: list[list[str]] = []

    def flush():
        a = np.array(buf, dtype=object)
        pos = a[:, 0].astype(np.int64)
        filt = a[:, 1].astype(str)
        gt = a[:, 2::2].astype(str)
        dp = a[:, 3::2].astype(str)
        missing = np.char.startswith(gt, ".")
        depth = np.where(dp == ".", "nan", dp).astype(np.float64)
        return pos, filt, missing, depth

    try:
        for line in proc.stdout:
            buf.append(line.rstrip("\n").split("\t"))
            if len(buf) >= CHUNK:
                yield flush()
                buf = []
        if buf:
            yield flush()
    finally:
        proc.stdout.close()
        rc = proc.wait()
    if rc != 0:
        raise RuntimeError(f"bcftools query failed on {vcf} {chrom}")


def _files_with(cfg: dict, chrom: str) -> list[Path]:
    return [Path(f) for f in cfg["input"]["vcf"]["files"] if index_counts(Path(f)).get(chrom, 0) > 0]


def _mean_depth(depth: np.ndarray, idx: np.ndarray) -> np.ndarray:
    sub = depth[:, idx]
    n = np.sum(~np.isnan(sub), axis=1)
    tot = np.nansum(sub, axis=1)
    return np.divide(tot, n, out=np.zeros(len(tot)), where=n > 0)


def read_samples(path: Path) -> list[tuple[str, str, str]]:
    rows = [l.rstrip("\n").split("\t") for l in Path(path).read_text().splitlines()[1:] if l]
    return [(r[0], r[1], r[2]) for r in rows]


def sample_sets(samples: list[tuple[str, str, str]]) -> dict[str, list[str]]:
    """mask name -> VCF sample names ('global' = every non-excluded sample)."""
    sets = {"global": [v for v, _c, _g in samples]}
    for v, _c, g in samples:
        sets.setdefault(g, []).append(v)
    return sets


def _vcf_sample_order(vcf: Path) -> list[str]:
    out = subprocess.run(["bcftools", "query", "-l", str(vcf)], capture_output=True, text=True, check=True)
    return out.stdout.split()


def depth_histograms(cfg: dict, chrom: str, sets: dict[str, list[str]]) -> dict[str, dict[int, int]]:
    hists = {m: {} for m in sets}
    for vcf in _files_with(cfg, chrom):
        order = _vcf_sample_order(vcf)
        idx = {m: np.array([order.index(s) for s in names]) for m, names in sets.items()}
        for _pos, _filt, _miss, depth in _chunks(vcf, chrom):
            for m, ix in idx.items():
                md = _mean_depth(depth, ix)
                bins = np.minimum((md[md > 0] / BIN).astype(np.int64), MAX_BINS - 1)
                vals, counts = np.unique(bins, return_counts=True)
                for v, c in zip(vals.tolist(), counts.tolist()):
                    hists[m][v] = hists[m].get(v, 0) + c
    return hists


def median_depth(hists: list[dict]) -> float:
    total: dict[int, int] = {}
    for h in hists:
        for b, c in h.items():
            total[int(b)] = total.get(int(b), 0) + c
    n = sum(total.values())
    if n == 0:
        return 0.0
    run = 0
    for b in sorted(total):
        run += total[b]
        if run * 2 >= n:
            return (b + 0.5) * BIN
    return 0.0


def compute_masks(cfg: dict, chrom: str, length: int, sets: dict[str, list[str]],
                  medians: dict[str, float]) -> dict[str, np.ndarray]:
    th = thresholds(cfg)
    ext = _external_array(cfg["input"].get("external_mask"), chrom, length)
    out = {m: np.zeros(length, dtype=bool) for m in sets}
    for vcf in _files_with(cfg, chrom):
        order = _vcf_sample_order(vcf)
        idx = {m: np.array([order.index(s) for s in names]) for m, names in sets.items()}
        for pos, filt, miss, depth in _chunks(vcf, chrom):
            pass_ok = np.isin(filt, ["PASS", "."]) if th["require_pass"] else np.ones(len(pos), bool)
            for m, ix in idx.items():
                called = 1.0 - miss[:, ix].mean(axis=1)
                md = _mean_depth(depth, ix)
                lo, hi = th["depth_min_factor"] * medians[m], th["depth_max_factor"] * medians[m]
                ok = pass_ok & (called >= th["min_called_fraction"]) & (md >= lo) & (md <= hi)
                out[m][pos[ok] - 1] = True
    if ext is not None:
        for arr in out.values():
            arr &= ext
    return out


def whole_chromosome_masks(cfg: dict, chrom: str, length: int, sets) -> dict[str, np.ndarray]:
    """Variants-only VCF: callable sites are unknown. Use the external mask if
    given, otherwise the whole chromosome (with a warning)."""
    ext = _external_array(cfg["input"].get("external_mask"), chrom, length)
    if ext is None:
        print(f"WARNING: {chrom}: the VCF holds variants only and no external mask is given; "
              "using the chromosome length as callable length (diversity statistics will be less "
              "trustworthy)", file=sys.stderr)
        ext = np.ones(length, dtype=bool)
    return {m: ext.copy() for m in sets}


def _fai_length(cfg: dict, chrom: str) -> int:
    fai = Path(str(cfg["input"]["reference"]) + ".fai")
    for line in fai.read_text().splitlines():
        f = line.split("\t")
        if f[0] == chrom:
            return int(f[1])
    raise RuntimeError(f"{chrom} not in {fai}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    h = sub.add_parser("hist")
    h.add_argument("--config-json", required=True)
    h.add_argument("--samples", required=True, type=Path)
    h.add_argument("--chrom", required=True)
    h.add_argument("--out", required=True, type=Path)
    m = sub.add_parser("median")
    m.add_argument("--hists", nargs="+", required=True, type=Path)
    m.add_argument("--out", required=True, type=Path)
    k = sub.add_parser("mask")
    k.add_argument("--config-json", required=True)
    k.add_argument("--samples", required=True, type=Path)
    k.add_argument("--chrom", required=True)
    k.add_argument("--medians", required=True, type=Path)
    a = ap.parse_args(argv)

    if a.cmd == "median":
        loaded = [json.loads(p.read_text()) for p in a.hists]
        names = sorted({s for hh in loaded for s in hh})
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps({s: median_depth([hh.get(s, {}) for hh in loaded]) for s in names}, indent=2))
        return 0
    cfg = json.loads(a.config_json)
    sets = sample_sets(read_samples(a.samples))
    variants_only = cfg["input"]["vcf"].get("sites", "all") == "variants"
    if a.cmd == "hist":
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps({m_: {} for m_ in sets} if variants_only
                                    else depth_histograms(cfg, a.chrom, sets)))
        return 0
    length = _fai_length(cfg, a.chrom)
    if variants_only:
        masks = whole_chromosome_masks(cfg, a.chrom, length, sets)
    else:
        masks = compute_masks(cfg, a.chrom, length, sets, json.loads(a.medians.read_text()))
    for name, arr in masks.items():
        _write_bed(mask_bed(cfg, name, a.chrom), a.chrom, arr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
