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
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

from . import params

DEFAULTS = {"profile": "fst", "block_variants": 10_000}


def settings(cfg: dict) -> dict:
    return params.settings(cfg, "fst", DEFAULTS)


def selected_chromosomes(cfg: dict) -> list[str]:
    return params.selected_chromosomes(cfg, settings(cfg))


def validate(cfg: dict) -> None:
    params.raise_if(params.problems(cfg, "fst", settings(cfg), positive=("block_variants",)))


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


def _members(samples_tsv: Path) -> dict[str, str]:
    return {c: g for _v, c, g in (l.split("\t") for l in samples_tsv.read_text().splitlines()[1:] if l)}


def allele_counts(cfg: dict, zarrs: list[Path], chroms: list[str], samples_tsv: Path,
                  groups: tuple[str, str], block: int = 50_000) -> tuple[np.ndarray, np.ndarray]:
    """Reference and alternate allele counts of each group at every site (biallelic
    stage), read by blocks of sites so memory does not grow with chromosome length."""
    import zarr

    s = settings(cfg)
    regions = (cfg.get("regions") or {}).get(s.get("region_set") or "", None)
    group_of = _members(samples_tsv)
    acs = ([], [])
    for chrom, path in zip(chroms, zarrs):
        root = zarr.open(str(path), mode="r")
        names = [str(x) for x in root["samples"][:]]
        idx = [[j for j, n in enumerate(names) if group_of.get(n) == g] for g in groups]
        for g, ix in zip(groups, idx):
            if not ix:
                raise SystemExit(f"fst: group '{g}' has no sample in {path}")
        pos = np.asarray(root["variants/POS"][:])
        keep = np.ones(len(pos), dtype=bool)
        if regions is not None:
            keep = np.zeros(len(pos), dtype=bool)
            for r in regions:
                if r["chrom"] == chrom:
                    keep |= (pos >= r["start"]) & (pos <= r["end"])
        gt_store = root["calldata/GT"]
        for lo in range(0, len(pos), block):
            k = keep[lo:lo + block]
            if not k.any():
                continue
            gt = np.asarray(gt_store[lo:lo + block])[k]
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


def _fmt(x) -> str:
    return "" if x is None or (isinstance(x, float) and math.isnan(x)) else format(float(x), ".10g")


PAIR_COLS = ["group1", "group2", "fst", "se", "z", "n_variants", "n_blocks"]


def compute(cfg: dict, zarrs: list[Path], chroms: list[str], samples_tsv: Path,
            group1: str, group2: str, out: Path) -> None:
    ac1, ac2 = allele_counts(cfg, zarrs, chroms, samples_tsv, (group1, group2))
    r = hudson(ac1, ac2, settings(cfg)["block_variants"])
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\t".join(PAIR_COLS) + "\n" + "\t".join(
        [group1, group2, _fmt(r["fst"]), _fmt(r["se"]), _fmt(r["z"]), str(r["n_variants"]), str(r["n_blocks"])]) + "\n")


def gather(parts: list[Path], groups: list[str], outdir: Path) -> None:
    rows = []
    for p in parts:
        with open(p, newline="") as fh:
            rows += list(csv.DictReader(fh, delimiter="\t"))
    outdir.mkdir(parents=True, exist_ok=True)
    with open(outdir / "fst_pairs.tsv", "w") as fh:
        fh.write("\t".join(PAIR_COLS) + "\n")
        for r in rows:
            fh.write("\t".join(r[c] for c in PAIR_COLS) + "\n")
    by = {}
    for r in rows:
        by[(r["group1"], r["group2"])] = by[(r["group2"], r["group1"])] = r
    groups = sorted(groups)
    for key, name in (("fst", "fst.tsv"), ("se", "fst_se.tsv"), ("z", "fst_zscore.tsv")):
        with open(outdir / name, "w") as fh:
            fh.write("\t".join(["group", *groups]) + "\n")
            for a in groups:
                fh.write("\t".join([a, *("" if a == b else by[(a, b)][key] for b in groups)]) + "\n")


def plot(cfg: dict, outdir: Path, colors_tsv: Path, figdir: Path) -> None:
    from .figures import new_figure, read_colors, save_figure, set_title

    with open(outdir / "fst.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    with open(outdir / "fst_zscore.tsv", newline="") as fh:
        zrows = {r["group"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with open(outdir / "fst_se.tsv", newline="") as fh:
        serows = {r["group"]: r for r in csv.DictReader(fh, delimiter="\t")}
    groups = [r["group"] for r in rows]
    labels = {g: v["label"] for g, v in read_colors(colors_tsv).items()}
    m = np.array([[float(r[b]) if r[b] else np.nan for b in groups] for r in rows])
    fig, ax = new_figure("single", height_mm=80)
    im = ax.imshow(m, cmap="viridis", vmin=0)
    for i, a in enumerate(groups):
        for j, b in enumerate(groups):
            if i != j and not np.isnan(m[i, j]):
                z = zrows[a][b]
                text = f"{m[i, j]:.3f}" + (f"\nz={float(z):.1f}" if z else "")
                ax.text(j, i, text, ha="center", va="center", fontsize=5,
                        color="white" if m[i, j] < np.nanmax(m) * 0.6 else "black")
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([labels.get(g, g) for g in groups], rotation=45, ha="right")
    ax.set_yticks(range(len(groups)))
    ax.set_yticklabels([labels.get(g, g) for g in groups])
    fig.colorbar(im, ax=ax, label="Hudson Fst", shrink=0.8)
    set_title(ax, "Pairwise Hudson Fst", cfg)
    pairs_ = [(a, b) for a in groups for b in groups if a != b]
    save_figure(fig, figdir, "fst_heatmap",
                {"group1": [a for a, _b in pairs_], "group2": [b for _a, b in pairs_],
                 "fst": [rows[groups.index(a)][b] for a, b in pairs_],
                 "se": [serows[a][b] for a, b in pairs_], "z": [zrows[a][b] for a, b in pairs_]}, cfg)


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
        plot(json.loads(a.config_json), a.outdir, a.colors, a.figdir)
    return 0
