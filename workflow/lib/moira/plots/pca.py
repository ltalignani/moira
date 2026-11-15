"""PCA figures: scree plot and sample scatters (PC1-PC2, PC3-PC4)."""
from __future__ import annotations

from pathlib import Path

from ..figures import (
    MARKERS,
    assign_colors,
    new_figure,
    read_colors,
    save_figure,
    set_title,
)
from ..tables import read_tsv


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
    rows = read_tsv(outdir / "pca_coords.tsv")
    var = read_tsv(outdir / "pca_variance.tsv")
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
