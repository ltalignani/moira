"""PCA (scikit-allel2) on the pca filter-profile stage."""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

from . import params
from .genotypes import in_regions
from .mask import read_samples
from .tables import fmt

N_COMPONENTS = 10


ANALYSIS = params.Analysis("pca", {"profile": "pca", "n_components": N_COMPONENTS, "scaler": "patterson"})


def validate(cfg: dict) -> None:
    params.raise_if(ANALYSIS.problems(cfg))


def principal_components(gt: np.ndarray, n_components: int, scaler: str):
    """PCA (scikit-allel2) of genotype calls `gt` (variants x samples x 2): the
    coordinates (samples x k), components (k x variants) and explained variance
    ratios, k = n_components capped by the samples and variants. Fixed sign
    convention: the largest loading of each axis is positive."""
    import allel2

    gn = allel2.GenotypeArray(gt).to_n_alt()
    k = min(n_components, gn.shape[1] - 1, gn.shape[0])
    coords, model = allel2.pca(gn, n_components=k, scaler=scaler)
    comps = model.components_.copy()
    for i in range(k):
        if comps[i][np.argmax(np.abs(comps[i]))] < 0:
            coords[:, i] *= -1
            comps[i] *= -1
    return coords, comps, list(model.explained_variance_ratio_)


def _read_meta(cfg: dict) -> dict[str, dict]:
    with open(cfg["input"]["metadata"]["table"], newline="") as fh:
        return {r["code"]: r for r in csv.DictReader(fh, delimiter="\t")}


def run(cfg: dict, zarrs: list[Path], chroms: list[str], samples_tsv: Path, outdir: Path) -> None:
    import zarr

    s = ANALYSIS.settings(cfg)
    regions = ANALYSIS.regions(cfg)
    gts, chrom_col, pos_col, names = [], [], [], None
    for chrom, path in zip(chroms, zarrs):
        root = zarr.open(str(path), mode="r")
        pos = np.asarray(root["variants/POS"][:])
        keep = in_regions(pos, chrom, regions)
        sample_names = [str(x) for x in root["samples"][:]]
        if names is None:
            names = sample_names
        elif names != sample_names:
            raise SystemExit(f"{path}: samples differ from the other chromosomes")
        gts.append(np.asarray(root["calldata/GT"][:])[keep])
        chrom_col += [chrom] * int(keep.sum())
        pos_col += pos[keep].tolist()
    gt = np.concatenate(gts, axis=0)
    if gt.shape[0] == 0:
        raise SystemExit("no variants left for PCA (check the filter profile, chromosomes and region set)")
    coords, comps, ratios = principal_components(gt, int(s["n_components"]), s["scaler"])
    k = coords.shape[1]

    outdir.mkdir(parents=True, exist_ok=True)
    pcs = [f"PC{i + 1}" for i in range(k)]
    meta = _read_meta(cfg)
    group_of = {c: g for _v, c, g in read_samples(samples_tsv)}
    extra = [c for c in next(iter(meta.values())) if c not in ("code",)]
    with open(outdir / "pca_coords.tsv", "w") as fh:
        fh.write("\t".join(["code", "group", *extra, *pcs]) + "\n")
        fh.writelines("\t".join([code, group_of[code], *(meta[code][c] for c in extra),
                                *(fmt(x) for x in coords[i])]) + "\n" for i, code in enumerate(names))
    with open(outdir / "pca_loadings.tsv", "w") as fh:
        fh.write("\t".join(["chrom", "pos", *pcs]) + "\n")
        fh.writelines("\t".join([chrom_col[j], str(pos_col[j]), *(fmt(comps[i][j]) for i in range(k))]) + "\n" for j in range(comps.shape[1]))
    with open(outdir / "pca_variance.tsv", "w") as fh:
        fh.write("pc\texplained_variance_ratio\n")
        fh.writelines(f"{pcs[i]}\t{fmt(r)}\n" for i, r in enumerate(ratios))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--config-json", required=True)
    r.add_argument("--chroms", nargs="+", required=True)
    r.add_argument("--zarrs", nargs="+", required=True, type=Path)
    r.add_argument("--samples", required=True, type=Path)
    r.add_argument("--outdir", required=True, type=Path)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--colors", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    cfg = json.loads(a.config_json)
    if a.cmd == "run":
        run(cfg, a.zarrs, a.chroms, a.samples, a.outdir)
    else:
        from .plots.pca import plot
        plot(cfg, a.outdir, a.colors, a.figdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
