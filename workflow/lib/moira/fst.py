"""Hudson Fst between groups with a block-jackknife standard error (scikit-allel2).

Input: the `fst` filter-profile stage (biallelic PASS SNPs, global callable
mask) of the selected chromosomes or region set. For each pair of groups,
sites segregating in both groups are kept; Fst is the ratio of summed
numerators and denominators, its standard error the jackknife over blocks of
`block_variants` consecutive sites, z = Fst / SE. Groups under the minimum
group size are skipped. Fst being symmetric, each pair is computed once (the
contrast A_vs_B with A before B) and the matrices give both directions.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

from . import params
from .genotypes import gt_blocks, open_samples
from .mask import read_samples
from .tables import read_tsv, write_tsv

DEFAULTS = {"profile": "fst", "block_variants": 10_000}


ANALYSIS = params.Analysis("fst", DEFAULTS)


def validate(cfg: dict) -> None:
    params.raise_if(ANALYSIS.problems(cfg, positive=("block_variants",)))


def computed_contrasts(contrasts: list[str], groups: list[str]) -> list[str]:
    """Fst is symmetric: of the contrasts A_vs_B and B_vs_A between kept groups,
    only A_vs_B with A before B is computed; the matrices give both directions."""
    kept = set(groups)
    out = []
    for c in contrasts:
        a, b = c.split("_vs_")
        if a in kept and b in kept and a < b:
            out.append(c)
    return out


def allele_counts(cfg: dict, zarrs: list[Path], chroms: list[str], samples_tsv: Path,
                  groups: tuple[str, str], block: int = 50_000) -> tuple[np.ndarray, np.ndarray]:
    """Reference and alternate allele counts of each group at every site (biallelic
    stage), read by blocks of sites so memory does not grow with chromosome length."""
    regions = ANALYSIS.regions(cfg)
    group_of = {c: g for _v, c, g in read_samples(samples_tsv)}
    acs = ([], [])
    for chrom, path in zip(chroms, zarrs):
        names = open_samples(path)
        idx = [[j for j, n in enumerate(names) if group_of.get(n) == g] for g in groups]
        for g, ix in zip(groups, idx):
            if not ix:
                raise SystemExit(f"fst: group '{g}' has no sample in {path}")
        for _pos, gt in gt_blocks(path, chrom, regions, block):
            for i, ix in enumerate(idx):
                sub = gt[:, ix]
                acs[i].append(np.column_stack([(sub == 0).sum(axis=(1, 2)), (sub == 1).sum(axis=(1, 2))]))
    empty = np.zeros((0, 2), dtype=int)
    return (np.concatenate(acs[0]) if acs[0] else empty), (np.concatenate(acs[1]) if acs[1] else empty)


def hudson(ac1: np.ndarray, ac2: np.ndarray, blen: int) -> dict:
    import allel2

    seg = (ac1 > 0).all(axis=1) & (ac2 > 0).all(axis=1)  # biallelic, segregating in both groups
    ac1, ac2 = ac1[seg], ac2[seg]
    n_blocks = len(ac1) // blen
    if n_blocks < 2:
        print(f"WARNING: fst: {len(ac1)} usable sites, fewer than 2 blocks of {blen}: "
              "no standard error (lower params.fst.block_variants)", file=sys.stderr)
        if len(ac1) == 0:
            return {"fst": math.nan, "se": math.nan, "z": math.nan, "n_variants": 0, "n_blocks": 0}
        num, den = allel2.hudson_fst(ac1, ac2)
        return {"fst": float(np.sum(num) / np.sum(den)), "se": math.nan, "z": math.nan,
                "n_variants": len(ac1), "n_blocks": n_blocks}
    fst, se, _vb, _vj = allel2.blockwise_hudson_fst(ac1, ac2, blen=blen)
    return {"fst": float(fst), "se": float(se), "z": float(fst / se) if se > 0 else math.nan,
            "n_variants": len(ac1), "n_blocks": n_blocks}


PAIR_COLS = ["group1", "group2", "fst", "se", "z", "n_variants", "n_blocks"]


def compute(cfg: dict, zarrs: list[Path], chroms: list[str], samples_tsv: Path,
            group1: str, group2: str, out: Path) -> None:
    ac1, ac2 = allele_counts(cfg, zarrs, chroms, samples_tsv, (group1, group2))
    r = hudson(ac1, ac2, ANALYSIS.settings(cfg)["block_variants"])
    write_tsv(out, PAIR_COLS, [{"group1": group1, "group2": group2, **r}])


def gather(parts: list[Path], groups: list[str], outdir: Path) -> None:
    rows = [r for p in parts for r in read_tsv(p)]
    write_tsv(outdir / "fst_pairs.tsv", PAIR_COLS, rows)
    by = {}
    for r in rows:
        by[(r["group1"], r["group2"])] = by[(r["group2"], r["group1"])] = r
    groups = sorted(groups)
    for key, name in (("fst", "fst.tsv"), ("se", "fst_se.tsv"), ("z", "fst_zscore.tsv")):
        with open(outdir / name, "w") as fh:
            fh.write("\t".join(["group", *groups]) + "\n")
            for a in groups:
                fh.write("\t".join([a, *("" if a == b else by[(a, b)][key] for b in groups)]) + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("compute")
    c.add_argument("--config-json", required=True)
    c.add_argument("--zarrs", nargs="+", required=True, type=Path)
    c.add_argument("--chroms", nargs="+", required=True)
    c.add_argument("--samples", required=True, type=Path)
    c.add_argument("--contrast", required=True)
    c.add_argument("--out", required=True, type=Path)
    g = sub.add_parser("gather")
    g.add_argument("--parts", nargs="+", required=True, type=Path)
    g.add_argument("--groups", nargs="+", required=True)
    g.add_argument("--outdir", required=True, type=Path)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--colors", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "compute":
        group1, group2 = a.contrast.split("_vs_")
        compute(json.loads(a.config_json), a.zarrs, a.chroms, a.samples, group1, group2, a.out)
    elif a.cmd == "gather":
        gather(a.parts, a.groups, a.outdir)
    else:
        from .plots.fst import plot
        plot(json.loads(a.config_json), a.outdir, a.colors, a.figdir)
    return 0
