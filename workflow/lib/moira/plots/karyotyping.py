"""Inversion karyotyping figures, per inversion: PC1-PC2 inside the region
(samples coloured by group, as in colors.tsv; the class boundaries on PC1 dashed) and the PC1 histogram
stacked by karyotype class."""
from __future__ import annotations

from pathlib import Path

from ..figures import OKABE_ITO, figure_name, new_figure, read_colors, save_figure, set_title
from ..karyotyping import KARYOTYPES
from ..tables import read_tsv

FIGURES = ("pc1_pc2", "pc1_histogram")
CLASS_COLORS = (OKABE_ITO[0], OKABE_ITO[6], OKABE_ITO[3])  # low PC1, heterozygous, high PC1


def boundaries(pc1: list[float], classes: list[int]) -> list[float]:
    """PC1 halfway between neighbouring classes."""
    return [(max(x for x, c in zip(pc1, classes) if c == k) + min(x for x, c in zip(pc1, classes) if c == k + 1)) / 2
            for k in (0, 1)]


def _draw_boundaries(ax, cuts: list[float]) -> None:
    for x in cuts:
        ax.axvline(x, color="#555555", linestyle="--", linewidth=0.6)


def plot(cfg: dict, name: str, outdir: Path, colors_tsv: Path, figdir: Path) -> None:
    rows = read_tsv(outdir / "karyotypes.tsv")
    ratios = [float(r["explained_variance_ratio"]) for r in read_tsv(outdir / "pca_variance.tsv")]
    pc1 = [float(r["PC1"]) for r in rows]
    classes = [int(r["class"]) for r in rows]
    cuts = boundaries(pc1, classes)

    fig, ax = new_figure("single", height_mm=80)
    style = read_colors(colors_tsv)
    pc2 = [float(r["PC2"]) for r in rows]
    for g in sorted({r["group"] for r in rows}):
        idx = [i for i, r in enumerate(rows) if r["group"] == g]
        ax.scatter([pc1[i] for i in idx], [pc2[i] for i in idx], c=style[g]["color"], marker=style[g]["marker"],
                   s=14, edgecolors="white", linewidths=0.3, label=style[g]["label"])
    _draw_boundaries(ax, cuts)
    ax.set_xlabel(f"PC1 ({100 * ratios[0]:.1f}%)")
    ax.set_ylabel(f"PC2 ({100 * ratios[1]:.1f}%)")
    ax.legend(frameon=False, loc="best")
    set_title(ax, f"Inversion {name}: PC1 vs PC2", cfg)
    save_figure(fig, figdir, figure_name("karyotyping", FIGURES[0], name),
                {"code": [r["code"] for r in rows], "group": [r["group"] for r in rows], "PC1": pc1, "PC2": pc2,
                 "class": classes}, cfg)

    fig, ax = new_figure("single", height_mm=60)
    bins = min(30, max(5, len(pc1) // 3))
    ax.hist([[x for x, c in zip(pc1, classes) if c == k] for k in range(3)], bins=bins, stacked=True,
            color=list(CLASS_COLORS), label=[f"{KARYOTYPES[k]} ({classes.count(k)})" for k in range(3)])
    _draw_boundaries(ax, cuts)
    ax.set_xlabel("PC1")
    ax.set_ylabel("Samples")
    ax.legend(frameon=False, loc="best")
    set_title(ax, f"Inversion {name}: PC1 classes (k-means, k=3)", cfg)
    save_figure(fig, figdir, figure_name("karyotyping", FIGURES[1], name),
                {"code": [r["code"] for r in rows], "PC1": pc1, "class": classes,
                 "karyotype": [KARYOTYPES[c] for c in classes]}, cfg)
