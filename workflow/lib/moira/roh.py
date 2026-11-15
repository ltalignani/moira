"""Runs of homozygosity (scikit-allel2 multinomial HMM) and weighted FROH.

One job per sample, on its group's multiallelic stage and callable mask. Per
chromosome, the HMM sees hets/homs at the sample's called variant sites; the
callable mask, minus the sample's missing genotypes, is the accessibility (a
missing genotype is not read as homozygous: register roh-missing-genotypes).
ROH shorter than `min_roh` are dropped. With a region set (overlapping regions
merged), only the regions are analysed and ROH are cut to them.
FROH = callable bases inside ROH / callable bases of the analysed regions,
summed over chromosomes (register: weighted-froh). Non-marginal ROH are also
counted apart, like the legacy count of ROH above 100 kb.
"""
from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import NamedTuple

import numpy as np

from . import params
from .genotypes import region_mask
from .inputcheck import chromosome_lengths
from .mask import load_bool_array, read_samples
from .tables import concat_tsv, read_tsv, write_tsv

DEFAULTS = {"phet_roh": 0.0015, "phet_nonroh": [0.0025, 0.01, 0.0015], "transition": 1e-6,
            "min_roh": 100_000}


ANALYSIS = params.Analysis("roh", DEFAULTS)


def validate(cfg: dict) -> None:
    s = ANALYSIS.settings(cfg)
    found = ANALYSIS.problems(cfg, non_negative=("min_roh",),
                              fractions={"phet_roh": (0, 1, False), "transition": (0, 1, False)})
    nonroh = s["phet_nonroh"]
    if (not isinstance(nonroh, list) or not nonroh
            or not all(isinstance(x, (int, float)) and not isinstance(x, bool) and 0 < x < 1 for x in nonroh)):
        found.append(f"params.roh.phet_nonroh: must be a list of probabilities in (0, 1) (got {nonroh!r})")
    params.raise_if(found)


def sample_genotypes(bcf: Path, code: str) -> tuple[np.ndarray, np.ndarray]:
    """Positions and (n_sites, 2) genotype calls of one sample (-1 = missing)."""
    pos, gv = [], []
    with subprocess.Popen(["bcftools", "query", "-s", code, "-f", "%POS[\t%GT]\n", str(bcf)],
                          stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            p, gt = line.rstrip("\n").split("\t")
            alleles = gt.replace("|", "/").split("/")
            if len(alleles) != 2:
                continue
            pos.append(int(p))
            gv.append([-1 if a == "." else int(a) for a in alleles])
    if proc.returncode != 0:
        raise RuntimeError(f"bcftools query failed on {bcf}")
    return np.asarray(pos, dtype="i8"), np.asarray(gv, dtype="i1").reshape(-1, 2)


def region_intervals(cfg: dict, chrom: str) -> list[tuple[int, int]] | None:
    """Regions of the region set on `chrom`, overlapping or touching ones merged
    (1-based, inclusive); None without a region set."""
    regions = ANALYSIS.regions(cfg)
    if regions is None:
        return None
    merged: list[list[int]] = []
    for lo, hi in sorted((r["start"], r["end"]) for r in regions if r["chrom"] == chrom):
        if merged and lo <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    return [(lo, hi) for lo, hi in merged]


def sample_accessible(accessible: np.ndarray, pos: np.ndarray, gv: np.ndarray) -> np.ndarray:
    """The callable mask with the sample's missing genotypes made inaccessible
    (the HMM would otherwise read them as homozygous)."""
    out = accessible.copy()
    missing = (gv < 0).any(axis=1)
    out[pos[missing] - 1] = False
    return out


SEGMENT_COLS = ["code", "chrom", "start", "stop", "length", "callable_length", "is_marginal"]
FROH_COLS = ["code", "n_roh", "roh_length", "roh_callable_length", "callable_length", "froh",
             "n_roh_nonmarginal", "roh_nonmarginal_length"]


class ChromInput(NamedTuple):
    """One chromosome of a sample's ROH job: its stage and its callable mask (None: no mask)."""
    chrom: str
    bcf: Path
    mask: Path | None


def chrom_segments(cfg: dict, code: str, inp: ChromInput, length: int) -> tuple[list[dict], int]:
    """ROH segments of one sample on one chromosome and the callable bases analysed."""
    import allel2

    s = ANALYSIS.settings(cfg)
    accessible = load_bool_array(inp.mask, length, inp.chrom) if inp.mask else np.ones(length, dtype=bool)
    bounds = region_intervals(cfg, inp.chrom)
    if bounds is not None:
        accessible &= region_mask(ANALYSIS.regions(cfg), inp.chrom, length)
    pos, gv = sample_genotypes(inp.bcf, code)
    if len(pos):
        keep = accessible[pos - 1]
        pos, gv = pos[keep], gv[keep]
    accessible = sample_accessible(accessible, pos, gv)
    called = (gv >= 0).all(axis=1)
    pos, gv = pos[called], gv[called]
    if len(pos) == 0:
        return [], int(accessible.sum())
    df, _contig_froh = allel2.roh_mhmm(allel2.GenotypeVector(gv), pos, phet_roh=s["phet_roh"],
                                       phet_nonroh=tuple(s["phet_nonroh"]), transition=s["transition"],
                                       min_roh=s["min_roh"], is_accessible=accessible, contig_size=length)
    segments = []
    for r in df.itertuples():
        # with a region set, ROH are cut to the analysed regions (the HMM spans the whole contig)
        pieces = ([(int(r.start), int(r.stop))] if bounds is None
                  else [(max(int(r.start), lo), min(int(r.stop), hi)) for lo, hi in bounds])
        for a, b in pieces:
            if b - a + 1 >= s["min_roh"]:
                segments.append({"code": code, "chrom": inp.chrom, "start": a, "stop": b, "length": b - a + 1,
                                 "callable_length": int(accessible[a - 1:b].sum()),
                                 "is_marginal": bool(r.is_marginal)})
    return segments, int(accessible.sum())


def froh_row(code: str, segments: list[dict], callable_total: int) -> dict:
    """Weighted FROH of one sample (NaN without callable bases)."""
    roh_callable = sum(x["callable_length"] for x in segments)
    nonmarginal = [x for x in segments if not x["is_marginal"]]
    return {"code": code, "n_roh": len(segments), "roh_length": sum(x["length"] for x in segments),
            "roh_callable_length": roh_callable, "callable_length": callable_total,
            "froh": roh_callable / callable_total if callable_total else math.nan,
            "n_roh_nonmarginal": len(nonmarginal), "roh_nonmarginal_length": sum(x["length"] for x in nonmarginal)}


def run_sample(cfg: dict, code: str, inputs: list[ChromInput], out_roh: Path, out_froh: Path) -> None:
    lengths = chromosome_lengths(cfg)
    segments, callable_total = [], 0
    for inp in inputs:
        segs, n_callable = chrom_segments(cfg, code, inp, lengths[inp.chrom])
        segments += segs
        callable_total += n_callable
    if not callable_total:
        print(f"WARNING: roh: {code} has no callable base in the analysed regions", file=sys.stderr)
    write_tsv(out_roh, SEGMENT_COLS, segments)
    write_tsv(out_froh, FROH_COLS, [froh_row(code, segments, callable_total)])


def gather(roh_parts: list[Path], froh_parts: list[Path], samples_tsv: Path, outdir: Path) -> None:
    group_of = {c: g for _v, c, g in read_samples(samples_tsv)}
    concat_tsv(roh_parts, outdir / "roh_segments.tsv")
    rows = [{**r, "group": group_of[r["code"]]} for p in froh_parts for r in read_tsv(p)]
    write_tsv(outdir / "froh.tsv", ["code", "group", *FROH_COLS[1:]], rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("sample")
    s.add_argument("--config-json", required=True)
    s.add_argument("--code", required=True)
    s.add_argument("--chroms", nargs="+", required=True)
    s.add_argument("--bcfs", nargs="+", required=True, type=Path)
    s.add_argument("--masks", nargs="*", default=[], type=Path)
    s.add_argument("--out-roh", required=True, type=Path)
    s.add_argument("--out-froh", required=True, type=Path)
    g = sub.add_parser("gather")
    g.add_argument("--roh", nargs="+", required=True, type=Path)
    g.add_argument("--froh", nargs="+", required=True, type=Path)
    g.add_argument("--samples", required=True, type=Path)
    g.add_argument("--outdir", required=True, type=Path)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--colors", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "sample":
        masks = a.masks if a.masks else [None] * len(a.chroms)
        inputs = [ChromInput(*x) for x in zip(a.chroms, a.bcfs, masks)]
        run_sample(json.loads(a.config_json), a.code, inputs, a.out_roh, a.out_froh)
    elif a.cmd == "gather":
        gather(a.roh, a.froh, a.samples, a.outdir)
    else:
        from .plots.roh import plot
        plot(json.loads(a.config_json), a.outdir, a.colors, a.figdir)
    return 0
