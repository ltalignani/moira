"""PCA (scikit-allel2) on the pca filter-profile stage, plus its figures."""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

from .config import ConfigError
from .figures import (MARKERS, assign_colors, fig_cfg, new_figure, read_colors,
                      save_figure, set_title)

N_COMPONENTS = 10


def settings(cfg: dict) -> dict:
    return {"profile": "pca", "n_components": N_COMPONENTS, "scaler": "patterson",
            **((cfg.get("params") or {}).get("pca") or {})}


def selected_chromosomes(cfg: dict) -> list[str]:
    chroms = cfg["genome"]["chromosomes"]
    return settings(cfg).get("chromosomes") or [c for c, v in chroms.items() if v["type"] == "autosome"]


def validate(cfg: dict) -> None:
    s, problems = settings(cfg), []
    for c in s.get("chromosomes") or []:
        if c not in cfg["genome"]["chromosomes"]:
            problems.append(f"params.pca.chromosomes: '{c}' is not in genome.chromosomes")
    rs = s.get("region_set")
    if rs and rs not in (cfg.get("regions") or {}):
        problems.append(f"params.pca.region_set: unknown region set '{rs}' "
                        f"(defined: {', '.join(cfg.get('regions') or {}) or 'none'})")
    if problems:
        raise ConfigError("Invalid Moira configuration:\n  - " + "\n  - ".join(problems))


def _read_meta(cfg: dict) -> dict[str, dict]:
    with open(cfg["input"]["metadata"]["table"], newline="") as fh:
        return {r["code"]: r for r in csv.DictReader(fh, delimiter="\t")}


def _fmt(x) -> str:
    return format(float(x), ".10g")


def run(cfg: dict, zarrs: list[Path], chroms: list[str], samples_tsv: Path, outdir: Path) -> None:
    import allel2
    import zarr

    s = settings(cfg)
    regions = (cfg.get("regions") or {}).get(s.get("region_set") or "", None)
    gts, chrom_col, pos_col, names = [], [], [], None
    for chrom, path in zip(chroms, zarrs):
        root = zarr.open(str(path), mode="r")
        pos = np.asarray(root["variants/POS"][:])
        keep = np.ones(len(pos), dtype=bool)
        if regions is not None:
            keep = np.zeros(len(pos), dtype=bool)
            for r in regions:
                if r["chrom"] == chrom:
                    keep |= (pos >= r["start"]) & (pos <= r["end"])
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
    gn = allel2.GenotypeArray(gt).to_n_alt()
    k = min(int(s["n_components"]), gn.shape[1] - 1, gn.shape[0])
    coords, model = allel2.pca(gn, n_components=k, scaler=s["scaler"])
    comps = model.components_.copy()
    for i in range(k):  # fixed sign convention: the largest loading of each axis is positive
        if comps[i][np.argmax(np.abs(comps[i]))] < 0:
            coords[:, i] *= -1
            comps[i] *= -1

    outdir.mkdir(parents=True, exist_ok=True)
    pcs = [f"PC{i + 1}" for i in range(k)]
    meta = _read_meta(cfg)
    group_of = {c: g for _v, c, g in (l.split("\t") for l in samples_tsv.read_text().splitlines()[1:] if l)}
    extra = [c for c in next(iter(meta.values())) if c not in ("code",)]
    with open(outdir / "pca_coords.tsv", "w") as fh:
        fh.write("\t".join(["code", "group", *extra, *pcs]) + "\n")
        for i, code in enumerate(names):
            fh.write("\t".join([code, group_of[code], *(meta[code][c] for c in extra),
                                *(_fmt(x) for x in coords[i])]) + "\n")
    with open(outdir / "pca_loadings.tsv", "w") as fh:
        fh.write("\t".join(["chrom", "pos", *pcs]) + "\n")
        for j in range(gn.shape[0]):
            fh.write("\t".join([chrom_col[j], str(pos_col[j]), *(_fmt(comps[i][j]) for i in range(k))]) + "\n")
    with open(outdir / "pca_variance.tsv", "w") as fh:
        fh.write("pc\texplained_variance_ratio\n")
        for i, r in enumerate(model.explained_variance_ratio_):
            fh.write(f"{pcs[i]}\t{_fmt(r)}\n")


def _read(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def point_style(cfg: dict, rows: list[dict], colors_tsv: Path) -> tuple[list[str], list[str], dict]:
    """Colour and marker of each sample: colour by `figures.color_by` (default
    the grouping column, using colors.tsv), marker by `figures.shape_by` if set,
    otherwise by group."""
    f = cfg.get("figures") or {}
    grouping = cfg["input"]["metadata"]["grouping_column"]
    color_by = f.get("color_by", grouping)
    table = read_colors(colors_tsv)
    if color_by == grouping:
        keys = [r["group"] for r in rows]
        colors = [table[k]["color"] for k in keys]
        labels = {k: table[k]["label"] for k in set(keys)}
    else:
        keys = [r[color_by] for r in rows]
        m = assign_colors(set(keys), {})
        colors = [m[k]["color"] for k in keys]
        labels = {k: k for k in set(keys)}
    if f.get("shape_by"):
        values = sorted({r[f["shape_by"]] for r in rows})
        shape_of = {v: MARKERS[i % len(MARKERS)] for i, v in enumerate(values)}
        markers = [shape_of[r[f["shape_by"]]] for r in rows]
    else:
        markers = [table[r["group"]]["marker"] for r in rows]
    return colors, markers, labels


def plot(cfg: dict, outdir: Path, colors_tsv: Path, figdir: Path) -> None:
    rows = _read(outdir / "pca_coords.tsv")
    var = _read(outdir / "pca_variance.tsv")
    ratios = [float(v["explained_variance_ratio"]) for v in var]
    colors, markers, labels = point_style(cfg, rows, colors_tsv)
    f = cfg.get("figures") or {}
    grouping = cfg["input"]["metadata"]["grouping_column"]
    color_by = f.get("color_by", grouping)
    keys = [r["group"] if color_by == grouping else r[color_by] for r in rows]

    fig, ax = new_figure("single", height_mm=60)
    ax.bar(range(1, len(ratios) + 1), [100 * r for r in ratios], color="#555555")
    ax.set_xlabel("Principal component")
    ax.set_ylabel("Variance explained (%)")
    ax.set_xticks(range(1, len(ratios) + 1))
    set_title(ax, "PCA scree plot", cfg)
    save_figure(fig, figdir, "pca_scree",
                {"pc": [v["pc"] for v in var], "explained_variance_ratio": ratios}, cfg)

    for a, b, name in ((1, 2, "pca_pc1_pc2"), (3, 4, "pca_pc3_pc4")):
        if len(ratios) < b:
            continue
        fig, ax = new_figure("single", height_mm=80)
        x = [float(r[f"PC{a}"]) for r in rows]
        y = [float(r[f"PC{b}"]) for r in rows]
        for key in sorted(set(keys)):
            idx = [i for i, k in enumerate(keys) if k == key]
            for mk in sorted({markers[i] for i in idx}):
                sel = [i for i in idx if markers[i] == mk]
                ax.scatter([x[i] for i in sel], [y[i] for i in sel], c=colors[sel[0]], marker=mk, s=14,
                           edgecolors="white", linewidths=0.3,
                           label=labels[key] if mk == markers[idx[0]] else None)
        ax.set_xlabel(f"PC{a} ({100 * ratios[a - 1]:.1f}%)")
        ax.set_ylabel(f"PC{b} ({100 * ratios[b - 1]:.1f}%)")
        ax.legend(frameon=False, loc="best")
        set_title(ax, f"PC{a} vs PC{b}", cfg)
        save_figure(fig, figdir, name,
                    {"code": [r["code"] for r in rows], "group": [r["group"] for r in rows],
                     f"PC{a}": x, f"PC{b}": y, "color": colors, "marker": markers}, cfg)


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
        plot(cfg, a.outdir, a.colors, a.figdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
