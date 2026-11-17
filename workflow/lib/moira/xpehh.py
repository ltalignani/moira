"""XP-EHH between two population groups per SNP (scikit-allel2), from phased data.

Input: the `xpehh` filter-profile stage (biallelic PASS SNPs, global callable
mask) of the phased haplotypes (moira.haplotypes: the phased VCF, else the raw
VCF when declared phased), restricted to the region set if given. Sites kept for a contrast: no
missing haplotype in either group and a pooled minor allele count above
floor(min_maf x haplotypes of the contrast) (the reference method's rule).
XP-EHH on physical positions (no genetic map, no gap limit), edges included by
default; positive values mean longer haplotypes in A (contrast A_vs_B, A the
first group in alphabetical order; B_vs_A, the opposite, is not computed). The
raw scores of every chromosome of the contrast are standardised together (mean 0, standard
deviation 1 over the genome; divergence xpehh-standardization); the table
keeps both. One job per contrast and chromosome, then one gather per contrast.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

from . import params
from .genotypes import contrast_genotypes
from .groups import contrast_groups
from .haplotypes import reconciliation_line
from .mask import read_samples
from .tables import read_tsv, write_tsv

DEFAULTS = {"profile": "xpehh", "min_maf": 0.05, "min_ehh": 0.05, "include_edges": True}
ANALYSIS = params.Analysis("xpehh", DEFAULTS)

RAW_COLUMNS = ["chrom", "pos", "xpehh_raw"]
COLUMNS = ["contrast", "chrom", "pos", "xpehh_raw", "xpehh"]


def validate(cfg: dict) -> None:
    s = ANALYSIS.settings(cfg)
    found = ANALYSIS.problems(cfg, fractions={"min_maf": (0, 0.5, True), "min_ehh": (0, 1, False)})
    if not isinstance(s["include_edges"], bool):
        found.append(f"params.xpehh.include_edges: must be true or false (got {s['include_edges']!r})")
    params.raise_if(found)


def keep_sites(h_a: np.ndarray, h_b: np.ndarray, min_maf: float) -> np.ndarray:
    """Sites (rows) complete in both groups whose pooled minor allele count
    exceeds floor(min_maf x haplotypes)."""
    complete = (h_a >= 0).all(axis=1) & (h_b >= 0).all(axis=1)
    n = h_a.shape[1] + h_b.shape[1]
    alt = (h_a == 1).sum(axis=1) + (h_b == 1).sum(axis=1)
    return complete & (np.minimum(alt, n - alt) > math.floor(min_maf * n))


def standardize_genome(raw: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Scores minus their mean over every chromosome, divided by their standard
    deviation (missing scores left missing)."""
    values = np.concatenate([v for v in raw.values()]) if raw else np.zeros(0)
    finite = values[np.isfinite(values)]
    if len(finite) < 2 or finite.std() == 0:
        return {c: np.full(len(v), np.nan) for c, v in raw.items()}
    mean, sd = finite.mean(), finite.std()
    return {c: (v - mean) / sd for c, v in raw.items()}


def compute_chromosome(cfg: dict, zarr: Path, chrom: str, samples_tsv: Path, contrast: str, out: Path,
                       reconciliation: Path | None = None) -> None:
    import allel2

    if reconciliation:
        print(f"xpehh: {contrast} {chrom}: {reconciliation_line(reconciliation)}", file=sys.stderr)
    s = ANALYSIS.settings(cfg)
    groups = contrast_groups(contrast)
    group_of = {c: g for _v, c, g in read_samples(samples_tsv)}
    pos, gt_a, gt_b = contrast_genotypes(zarr, chrom, ANALYSIS.regions(cfg), groups, group_of, "xpehh")
    if not len(pos):
        print(f"xpehh: {contrast} {chrom}: no site", file=sys.stderr)
        write_tsv(out, RAW_COLUMNS, [])
        return
    h_a = gt_a.reshape(len(pos), -1)
    h_b = gt_b.reshape(len(pos), -1)
    keep = keep_sites(h_a, h_b, s["min_maf"])
    incomplete = int((~((h_a >= 0).all(axis=1) & (h_b >= 0).all(axis=1))).sum())
    print(f"xpehh: {contrast} {chrom}: {len(pos)} sites, {int(keep.sum())} kept, {incomplete} dropped for a "
          f"missing haplotype", file=sys.stderr)
    if keep.sum() < 2:
        write_tsv(out, RAW_COLUMNS, [])
        return
    score = allel2.xpehh(h_a[keep], h_b[keep], pos[keep], min_ehh=s["min_ehh"], include_edges=s["include_edges"],
                         gap_scale=None, max_gap=None, use_threads=False)
    write_tsv(out, RAW_COLUMNS, [{"chrom": chrom, "pos": int(p), "xpehh_raw": float(v)}
                                 for p, v in zip(pos[keep], score)])


def gather(contrast: str, parts: list[Path], out: Path) -> None:
    raw = {}
    rows = {}
    for p in parts:
        r = read_tsv(p)
        if r:
            rows[r[0]["chrom"]] = r
            raw[r[0]["chrom"]] = np.array([float(x["xpehh_raw"]) if x["xpehh_raw"] != "" else np.nan for x in r])
    std = standardize_genome(raw)
    write_tsv(out, COLUMNS, [{"contrast": contrast, "chrom": c, "pos": x["pos"], "xpehh_raw": x["xpehh_raw"],
                              "xpehh": float(v)} for c, r in rows.items() for x, v in zip(r, std[c])])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("compute")
    c.add_argument("--config-json", required=True)
    c.add_argument("--zarr", required=True, type=Path)
    c.add_argument("--chrom", required=True)
    c.add_argument("--samples", required=True, type=Path)
    c.add_argument("--contrast", required=True)
    c.add_argument("--reconciliation", type=Path)
    c.add_argument("--out", required=True, type=Path)
    g = sub.add_parser("gather")
    g.add_argument("--contrast", required=True)
    g.add_argument("--parts", nargs="+", required=True, type=Path)
    g.add_argument("--out", required=True, type=Path)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--contrasts", nargs="+", required=True)
    p.add_argument("--tables", nargs="+", required=True, type=Path)
    p.add_argument("--colors", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "compute":
        compute_chromosome(json.loads(a.config_json), a.zarr, a.chrom, a.samples, a.contrast, a.out,
                           a.reconciliation)
    elif a.cmd == "gather":
        gather(a.contrast, a.parts, a.out)
    else:
        from .plots.selection_scans import plot_xpehh
        plot_xpehh(json.loads(a.config_json), dict(zip(a.contrasts, a.tables)), a.colors, a.figdir)
    return 0
