"""Inversion karyotyping (optional module `karyotyping`): for each inversion
declared in `inversions` (name, chrom, start, end), a PCA of the samples on the
variants inside the region, then PC1 split into three classes by k-means (k=3).
No threshold is chosen by hand.

The k-means is exact: in one dimension the optimal clusters are contiguous in
sorted order, so every pair of cut points is tried and the one with the least
within-class sum of squares is kept (deterministic, no seed, no initialisation).
Classes are numbered by increasing PC1: 0 and 2 are the two homozygous
karyotypes, 1 the heterozygous one. Which homozygous class carries the inverted
arrangement is not known from PC1's sign, so the labels name the PC1 side.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np

from . import params
from .mask import read_samples
from .pca import principal_components
from .tables import write_tsv

ANALYSIS = params.Analysis("karyotyping", {"profile": "pca", "scaler": "patterson"})
KARYOTYPES = ("homozygous_low_PC1", "heterozygous", "homozygous_high_PC1")  # by class 0, 1, 2
COLUMNS = ["inversion", "code", "group", "PC1", "PC2", "class", "karyotype"]
NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")  # an inversion name is part of file names


def validate(cfg: dict) -> None:
    out = ANALYSIS.problems(cfg, region_set=False)
    names = [inv["name"] for inv in cfg.get("inversions") or []]
    out += [f"inversions: name {n!r} must be letters, digits, '.', '_' or '-' (it names the result files)"
            for n in names if not NAME.match(n)]
    out += [f"inversions: name {n!r} is declared more than once" for n in sorted({n for n in names
                                                                                  if names.count(n) > 1})]
    params.raise_if(out)


def classify(pc1) -> list[int]:
    """Class (0, 1, 2 by increasing PC1) of each value of `pc1`: the k-means
    split (k=3) with the least within-class sum of squares. Equal values share
    a class. ValueError with fewer than 3 distinct values."""
    x = np.asarray(pc1, dtype=float)
    order = np.argsort(x, kind="stable")
    v = x[order]
    # class 0 is v[:i], class 1 v[i:j], class 2 v[j:]; a cut point never falls between equal values
    cut_points = np.flatnonzero(np.diff(v) > 0) + 1
    if len(cut_points) < 2:
        raise ValueError(f"PC1 has fewer than 3 distinct values ({len(cut_points) + 1}): no 3 classes")
    sum_v = np.concatenate([[0.0], np.cumsum(v)])  # prefix sums of v and v^2
    sum_v2 = np.concatenate([[0.0], np.cumsum(v * v)])

    def within(a, b):  # within-class sum of squares of v[a:b], vectorised over a or b
        return sum_v2[b] - sum_v2[a] - (sum_v[b] - sum_v[a]) ** 2 / (b - a)

    best = None
    for n, i in enumerate(cut_points[:-1]):
        second_cuts = cut_points[n + 1:]
        cost = within(0, i) + within(i, second_cuts) + within(second_cuts, len(v))
        m = int(np.argmin(cost))
        if best is None or cost[m] < best[0]:
            best = (cost[m], i, second_cuts[m])
    _, i, j = best
    classes = np.empty(len(v), dtype=int)
    classes[order] = np.repeat([0, 1, 2], [i, j - i, len(v) - j])
    return classes.tolist()


def declared_inversion(cfg: dict, name: str) -> dict:
    return next(inv for inv in cfg["inversions"] if inv["name"] == name)


def in_inversion(pos: np.ndarray, inv: dict) -> slice:
    """The variants of `inv` (start to end, inclusive) among positions `pos`
    sorted as in the stage, as a slice so only they are read."""
    return slice(int(np.searchsorted(pos, inv["start"], side="left")),
                 int(np.searchsorted(pos, inv["end"], side="right")))


def run(cfg: dict, name: str, zarr_path: Path, samples_tsv: Path, outdir: Path) -> None:
    """PCA inside the inversion `name` and the karyotype of every sample:
    outdir/karyotypes.tsv (COLUMNS) and outdir/pca_variance.tsv."""
    import zarr

    inv = declared_inversion(cfg, name)
    root = zarr.open(str(zarr_path), mode="r")
    region = in_inversion(np.asarray(root["variants/POS"][:]), inv)
    n_variants = region.stop - region.start
    if n_variants < 2:
        raise SystemExit(f"inversion {name}: {n_variants} variant(s) in {inv['chrom']}:{inv['start']}-"
                         f"{inv['end']} after the {ANALYSIS.settings(cfg)['profile']} filter profile; "
                         "no PCA")
    names = [str(x) for x in root["samples"][:]]
    coords, _comps, ratios = principal_components(np.asarray(root["calldata/GT"][region]), 2,
                                                  ANALYSIS.settings(cfg)["scaler"])
    try:
        classes = classify(coords[:, 0])
    except ValueError as exc:
        raise SystemExit(f"inversion {name}: {exc}") from None
    group_of = {c: g for _v, c, g in read_samples(samples_tsv)}
    rows = [{"inversion": name, "code": code, "group": group_of[code], "PC1": coords[i, 0],
             "PC2": coords[i, 1], "class": classes[i],
             "karyotype": KARYOTYPES[classes[i]]} for i, code in enumerate(names)]
    outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(outdir / "karyotypes.tsv", COLUMNS, rows)
    write_tsv(outdir / "pca_variance.tsv", ["pc", "explained_variance_ratio"],
              [{"pc": f"PC{i + 1}", "explained_variance_ratio": r} for i, r in enumerate(ratios)])
    counts = ", ".join(f"{KARYOTYPES[c]} {classes.count(c)}" for c in range(3))
    print(f"inversion {name}: {n_variants} variants, {len(names)} samples; {counts}", file=sys.stderr)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="inversion karyotyping: PCA in the region, k-means on PC1")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--config-json", required=True)
    r.add_argument("--inversion", required=True)
    r.add_argument("--zarr", required=True, type=Path)
    r.add_argument("--samples", required=True, type=Path)
    r.add_argument("--outdir", required=True, type=Path)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--inversion", required=True)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--colors", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    cfg = json.loads(a.config_json)
    if a.cmd == "run":
        run(cfg, a.inversion, a.zarr, a.samples, a.outdir)
    else:
        from .plots.karyotyping import plot
        plot(cfg, a.inversion, a.outdir, a.colors, a.figdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
