"""Local PCA figures: MDS axes along each chromosome and MDS scatter."""
from __future__ import annotations

from pathlib import Path

from ..figures import OKABE_ITO, new_figure, save_figure, set_title
from ..tables import read_tsv


def _corner_colors(corners: list[str]) -> list[str]:
    return [OKABE_ITO[(int(c) - 1) % len(OKABE_ITO)] if c else "#BBBBBB" for c in corners]


FIGURES = ("along_genome_MDS1", "along_genome_MDS2", "scatter")


def _empty_figures(cfg: dict, chrom: str, figdir: Path) -> None:
    for what in FIGURES:
        fig, ax = new_figure("single", height_mm=40)
        ax.text(0.5, 0.5, f"{chrom}: too few windows for local PCA", ha="center", va="center",
                transform=ax.transAxes)
        ax.set_axis_off()
        save_figure(fig, figdir, f"localpca_{what}_{chrom}", {"window": []}, cfg)


def plot(cfg: dict, mds: Path, figdir: Path, chroms: list[str]) -> None:
    rows = read_tsv(mds)
    for chrom in chroms:
        mine = [r for r in rows if r["chrom"] == chrom]
        if len(mine) < 2 or not all(r.get("MDS2") for r in mine):
            _empty_figures(cfg, chrom, figdir)
            continue
        mid = [(int(r["start"]) + int(r["end"])) / 2 / 1e6 for r in mine]
        corners = [r["corner"] for r in mine]
        colors = _corner_colors(corners)
        for col in ("MDS1", "MDS2"):  # one figure per axis
            fig, ax = new_figure("double", height_mm=45)
            values = [float(r[col]) for r in mine]
            ax.scatter(mid, values, c=colors, s=4, linewidths=0)
            ax.set_ylabel(col)
            ax.set_xlabel(f"{chrom} position (Mb)")
            set_title(ax, f"Local PCA {col} along {chrom}", cfg)
            save_figure(fig, figdir, f"localpca_along_genome_{col}_{chrom}",
                        {"window": [r["window"] for r in mine], "mid_mb": mid, col: values,
                         "corner": corners}, cfg)

        fig, ax = new_figure("single", height_mm=80)
        x, y = [float(r["MDS1"]) for r in mine], [float(r["MDS2"]) for r in mine]
        ax.scatter(x, y, c=colors, s=6, linewidths=0)
        for c in sorted({c for c in corners if c}):
            ax.scatter([], [], c=_corner_colors([c]), s=6, label=f"corner {c}")
        ax.set_xlabel("MDS1")
        ax.set_ylabel("MDS2")
        if any(corners):
            ax.legend(frameon=False, loc="best")
        set_title(ax, f"Local PCA MDS, {chrom}", cfg)
        save_figure(fig, figdir, f"localpca_scatter_{chrom}",
                    {"window": [r["window"] for r in mine], "MDS1": x, "MDS2": y, "corner": corners}, cfg)
