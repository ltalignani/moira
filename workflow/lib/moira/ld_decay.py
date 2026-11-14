"""LD decay per group, corrected by a permutation baseline (canonical method of the
legacy LD decay notebook, with seeds derived from the global seed).

Input: the `ld_decay` filter-profile stage (biallelic PASS SNPs, minor allele
frequency >= 0.10 over all samples), restricted to the group's callable mask
(unless `use_mask: false`) and to SNPs with a minor allele frequency above
`min_maf` (strict) within the group. For each window size, `n_reps` windows of
consecutive SNPs start at random; every `window_step`-th SNP (step = size //
`window_points`) is kept and Rogers-Huff r^2 is computed between all pairs,
with their distances, each pair on the individuals genotyped at both SNPs
(register: ld-missing-genotypes). The baseline is the mean r^2 of
`baseline_reps` windows of `baseline_window` SNPs whose individuals are
shuffled per SNP, which breaks linkage (register: ld-permutation). Distances
are binned between `n_bins` log-spaced edges (n_bins - 1 bins) from 10 bp to
the largest distance; the curve is the binned mean r^2 minus the baseline.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

from . import params
from .genotypes import gt_blocks, open_samples
from .inputcheck import _read_fai
from .mask import load_bool_array, read_samples
from .seeds import derive_seed, global_seed

DEFAULTS = {"profile": "ld_decay", "window_sizes": [50, 100, 200, 400, 800, 1600],
            "n_reps": [2000, 2000, 1000, 1000, 500, 500], "window_points": 50,
            "baseline_window": 30, "baseline_reps": 200, "n_bins": 200, "min_maf": 0.10}


def settings(cfg: dict) -> dict:
    return params.settings(cfg, "ld_decay", DEFAULTS)


def selected_chromosomes(cfg: dict) -> list[str]:
    return params.selected_chromosomes(cfg, settings(cfg))


def validate(cfg: dict) -> None:
    s = settings(cfg)
    found = params.problems(cfg, "ld_decay", s,
                            positive=("window_points", "baseline_window", "baseline_reps", "n_bins"),
                            fractions={"min_maf": (-1e-12, 0.5, False)})
    sizes, reps = s["window_sizes"], s["n_reps"]
    ok = lambda v: isinstance(v, list) and v and all(isinstance(x, int) and not isinstance(x, bool) and x > 1 for x in v)  # noqa: E731
    if not ok(sizes) or not ok(reps):
        found.append("params.ld_decay.window_sizes and n_reps: lists of integers > 1")
    elif len(sizes) != len(reps):
        found.append(f"params.ld_decay: {len(sizes)} window_sizes but {len(reps)} n_reps")
    params.raise_if(found)


# ---- sampling --------------------------------------------------------------------------------
def pair_r2(gn: np.ndarray) -> np.ndarray:
    """Squared correlation of alternate allele counts (Rogers-Huff r^2) between
    every pair of SNPs (condensed order), each pair using only the individuals
    genotyped at both SNPs (-1 = missing)."""
    valid = (gn >= 0).astype(float)
    x = np.where(gn >= 0, gn, 0).astype(float)
    n = valid @ valid.T
    sx, sy = x @ valid.T, valid @ x.T
    sxy = x @ x.T
    sxx, syy = (x * x) @ valid.T, valid @ (x * x).T
    with np.errstate(invalid="ignore", divide="ignore"):
        r = (n * sxy - sx * sy) / np.sqrt((n * sxx - sx ** 2) * (n * syy - sy ** 2))
    i, k = np.triu_indices(len(gn), 1)
    return r[i, k] ** 2


def collect_ld(pos: np.ndarray, gn: np.ndarray, n_rep: int, window_size: int, window_step: int,
               rng: np.random.Generator, permute: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """Distances and r^2 of all SNP pairs in `n_rep` random windows (legacy
    collect_ld_distance: start drawn in [0, n - window_size)). With `permute`,
    the individuals of each SNP of a (copied) window are shuffled independently,
    which breaks linkage whatever the group size (register: ld-permutation)."""
    if pos.shape[0] <= window_size:
        print(f"WARNING: ld_decay: {pos.shape[0]} SNPs, not more than the window size {window_size}; "
              "window size skipped", file=sys.stderr)
        return np.zeros(0, dtype="i8"), np.zeros(0)
    dist, r2 = [], []
    for _ in range(n_rep):
        start = int(rng.integers(0, pos.shape[0] - window_size))
        posr = pos[start:start + window_size:window_step]
        gnr = np.array(gn[start:start + window_size:window_step])
        if permute:
            for j in range(len(gnr)):
                gnr[j] = rng.permutation(gnr[j])
        i, k = np.triu_indices(len(posr), 1)
        dist.append(posr[k] - posr[i])
        r2.append(pair_r2(gnr))
    return np.concatenate(dist), np.concatenate(r2)


def group_snps(cfg: dict, zarr_path: Path, chrom: str, codes: list[str],
               mask: Path | None) -> tuple[np.ndarray, np.ndarray]:
    """Positions and alternate allele counts (n_alt, -1 missing) of the group's
    common biallelic SNPs on one chromosome."""
    s = settings(cfg)
    regions = (cfg.get("regions") or {}).get(s.get("region_set") or "", None)
    col = {n: i for i, n in enumerate(open_samples(zarr_path))}
    idx = [col[c] for c in codes]
    accessible = None
    if mask:
        accessible = load_bool_array(mask, _read_fai(Path(cfg["input"]["reference"]))[chrom], chrom)
    pos_out, gn_out = [], []
    for pos, gt in gt_blocks(zarr_path, chrom, regions):
        gt = gt[:, idx]
        if accessible is not None:
            keep = accessible[pos - 1]
            pos, gt = pos[keep], gt[keep]
        called = (gt >= 0)
        n_alt_alleles = (gt == 1).sum(axis=(1, 2))
        n_called = called.sum(axis=(1, 2))
        with np.errstate(invalid="ignore", divide="ignore"):
            af = n_alt_alleles / n_called
        common = (np.minimum(af, 1 - af) > s["min_maf"]) & (n_called > 0)
        gn = np.where(called.all(axis=2), gt.sum(axis=2), -1).astype("i1")
        pos_out.append(pos[common])
        gn_out.append(gn[common])
    if not pos_out:
        return np.zeros(0, dtype="i8"), np.zeros((0, len(idx)), dtype="i1")
    return np.concatenate(pos_out), np.concatenate(gn_out)


def curve(cfg: dict, pos: np.ndarray, gn: np.ndarray, group: str, chrom: str) -> list[dict]:
    from scipy.stats import binned_statistic

    s = settings(cfg)
    seed = global_seed(cfg)
    rng = np.random.default_rng(derive_seed(seed, "ld_decay-baseline", group, chrom))
    _d, r2_perm = collect_ld(pos, gn, s["baseline_reps"], s["baseline_window"], 1, rng, permute=True)
    baseline = float(np.nanmean(r2_perm)) if len(r2_perm) else math.nan
    dists, r2s = [], []
    for size, n_rep in zip(s["window_sizes"], s["n_reps"]):
        rng = np.random.default_rng(derive_seed(seed, "ld_decay", group, chrom, size))
        d, r = collect_ld(pos, gn, n_rep, size, max(1, size // s["window_points"]), rng)
        dists.append(d)
        r2s.append(r)
    dist, r2 = np.concatenate(dists), np.concatenate(r2s)
    finite = np.isfinite(r2)
    dist, r2 = dist[finite], r2[finite]
    if len(dist) == 0 or dist.max() <= 10:
        print(f"WARNING: ld_decay: no SNP pair for {group} on {chrom}", file=sys.stderr)
        return []
    bins = np.logspace(1, np.log10(dist.max()), s["n_bins"])
    mean, edges, _ = binned_statistic(dist, r2, statistic=np.nanmean, bins=bins)
    count, _e, _ = binned_statistic(dist, r2, statistic="count", bins=bins)
    mid = (edges[:-1] + edges[1:]) / 2
    return [{"group": group, "chrom": chrom, "distance": mid[i], "r2": mean[i], "baseline": baseline,
             "ld": mean[i] - baseline, "n_pairs": int(count[i])} for i in range(len(mid))]


COLS = ["group", "chrom", "distance", "r2", "baseline", "ld", "n_pairs"]


def _fmt(x) -> str:
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    if isinstance(x, str):
        return x
    return "" if not np.isfinite(x) else format(float(x), ".10g")


def compute(cfg: dict, zarr_path: Path, chrom: str, group: str, samples_tsv: Path,
            mask: Path | None, out: Path) -> None:
    codes = [c for _v, c, g in read_samples(samples_tsv) if g == group]
    pos, gn = group_snps(cfg, zarr_path, chrom, codes, mask)
    rows = curve(cfg, pos, gn, group, chrom)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join(_fmt(r[c]) for c in COLS) + "\n")


def gather(parts: list[Path], out: Path) -> None:
    with open(out, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for p in parts:
            for line in p.read_text().splitlines()[1:]:
                fh.write(line + "\n")


LINESTYLES = ["-", "--", ":", "-."]


def plot(cfg: dict, table: Path, groups: list[str], chroms: list[str], colors_tsv: Path, figdir: Path) -> None:
    from .figures import new_figure, read_colors, save_figure, set_title

    colors = read_colors(colors_tsv)
    with open(table, newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["ld"]]
    for g in groups:
        mine = [r for r in rows if r["group"] == g]
        fig, ax = new_figure("single", height_mm=60)
        for i, c in enumerate(chroms):  # the group's colour, one line style per chromosome
            pts = [r for r in mine if r["chrom"] == c]
            if pts:
                ax.plot([float(r["distance"]) for r in pts], [float(r["ld"]) for r in pts],
                        color=colors[g]["color"], linestyle=LINESTYLES[i % len(LINESTYLES)], label=c)
        ax.set_xscale("log")
        ax.set_xlabel("Distance (bp)")
        ax.set_ylabel("r$^2$ minus permutation baseline")
        if mine:
            ax.legend(frameon=False, loc="best", title=colors[g]["label"])
        set_title(ax, f"LD decay, {colors[g]['label']}", cfg)
        save_figure(fig, figdir, f"ld_decay_{g}",
                    {"chrom": [r["chrom"] for r in mine], "distance": [r["distance"] for r in mine],
                     "ld": [r["ld"] for r in mine]}, cfg)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("compute")
    c.add_argument("--config-json", required=True)
    c.add_argument("--zarr", required=True, type=Path)
    c.add_argument("--chrom", required=True)
    c.add_argument("--group", required=True)
    c.add_argument("--samples", required=True, type=Path)
    c.add_argument("--mask", type=Path)
    c.add_argument("--out", required=True, type=Path)
    g = sub.add_parser("gather")
    g.add_argument("--parts", nargs="+", required=True, type=Path)
    g.add_argument("--out", required=True, type=Path)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--table", required=True, type=Path)
    p.add_argument("--groups", nargs="+", required=True)
    p.add_argument("--chroms", nargs="+", required=True)
    p.add_argument("--colors", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "compute":
        compute(json.loads(a.config_json), a.zarr, a.chrom, a.group, a.samples, a.mask, a.out)
    elif a.cmd == "gather":
        gather(a.parts, a.out)
    else:
        plot(json.loads(a.config_json), a.table, a.groups, a.chroms, a.colors, a.figdir)
    return 0
