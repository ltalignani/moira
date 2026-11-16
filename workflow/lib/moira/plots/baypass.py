"""BayPass figures: XtXst along each chromosome, C2 along the genome per
contrast, and the shared Omega matrix as correlations between groups. XtXst
and C2 involve every group or both groups of a contrast, pointing to none, so
their points alternate two greys between chromosomes."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..baypass import contrast_matrix
from ..figures import figure_name, new_figure, read_colors, save_figure, set_title
from ..groups import contrast_groups
from ..tables import read_tsv
from .genome import GenomeAxis

GREYS = ("#4D4D4D", "#A6A6A6")


def _xtx(cfg, rows, chroms, figdir):
    for chrom in chroms:
        sub = [r for r in rows if r["chrom"] == chrom]
        x = [int(r["pos"]) / 1e6 for r in sub]
        y = [float(r["XtXst"]) for r in sub]
        fig, ax = new_figure("double", height_mm=55)
        ax.scatter(x, y, s=2, linewidths=0, color=GREYS[0])
        ax.set_xlabel(f"Position on {chrom} (Mb)")
        ax.set_ylabel("XtXst")
        set_title(ax, f"BayPass XtXst, {chrom}", cfg)
        save_figure(fig, figdir, figure_name("baypass", "xtx", chrom),
                    {"pos": [int(r["pos"]) for r in sub], "XtXst": y}, cfg)


def _c2(cfg, contrast, rows, axis, colors, figdir):
    a, b = contrast_groups(contrast)
    fig, ax = new_figure("double", height_mm=55)
    data = {"chrom": [], "pos": [], "genome_mb": [], "C2": []}
    for k, c in enumerate(axis.chroms):
        sub = [r for r in rows if r["chrom"] == c]
        x = [axis.mb(c, int(r["pos"])) for r in sub]
        y = [float(r["C2"]) for r in sub]
        ax.scatter(x, y, s=2, linewidths=0, color=GREYS[k % 2])
        data["chrom"] += [c] * len(sub)
        data["pos"] += [int(r["pos"]) for r in sub]
        data["genome_mb"] += x
        data["C2"] += y
    axis.finish(ax)
    ax.set_ylabel("C2")
    set_title(ax, f"BayPass C2, {colors[a]['label']} vs {colors[b]['label']}", cfg)
    save_figure(fig, figdir, figure_name("baypass", "c2", contrast), data, cfg)


def _omega(cfg, groups, outdir, colors, figdir):
    table = read_tsv(Path(outdir) / "omega.tsv")
    cov = np.array([[float(r[g]) for g in groups] for r in table])
    sd = np.sqrt(np.diag(cov))
    cor = cov / np.outer(sd, sd)
    labels = [colors[g]["label"] for g in groups]
    fig, ax = new_figure("single", height_mm=75)
    mesh = ax.imshow(cor, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(len(groups)), labels, rotation=45, ha="right")
    ax.set_yticks(range(len(groups)), labels)
    for i in range(len(groups)):
        for j in range(len(groups)):
            ax.text(j, i, f"{cor[i, j]:.2f}", ha="center", va="center", fontsize=6)
    fig.colorbar(mesh, ax=ax, label="Correlation (Omega)", shrink=0.8)
    set_title(ax, "BayPass Omega", cfg)
    save_figure(fig, figdir, figure_name("baypass", "omega"),
                {"group": [g for g in groups for _ in groups], "other": [h for _ in groups for h in groups],
                 "covariance": cov.ravel().tolist(), "correlation": cor.ravel().tolist()}, cfg)


def plot(cfg: dict, groups: list[str], outdir: Path, colors_tsv: Path, figdir: Path) -> None:
    from ..baypass import ANALYSIS

    colors = read_colors(colors_tsv)
    chroms = ANALYSIS.chromosomes(cfg)
    _xtx(cfg, read_tsv(Path(outdir) / "xtx.tsv"), chroms, figdir)
    axis = GenomeAxis(cfg, chroms)
    contrasts, _rows = contrast_matrix(groups)
    for c in contrasts:
        _c2(cfg, c, read_tsv(Path(outdir) / f"{c}.c2.tsv"), axis, colors, figdir)
    _omega(cfg, groups, outdir, colors, figdir)
