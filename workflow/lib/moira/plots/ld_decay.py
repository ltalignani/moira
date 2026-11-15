"""LD decay curves, one figure per group."""
from __future__ import annotations

from pathlib import Path

from ..figures import new_figure, read_colors, save_figure, set_title
from ..tables import read_tsv


LINESTYLES = ["-", "--", ":", "-."]


def plot(cfg: dict, table: Path, groups: list[str], chroms: list[str], colors_tsv: Path, figdir: Path) -> None:
    colors = read_colors(colors_tsv)
    rows = [r for r in read_tsv(table) if r["ld"]]
    for g in groups:
        mine = [r for r in rows if r["group"] == g]
        fig, ax = new_figure("single", height_mm=60)
        for i, c in enumerate(chroms):  # the group's colour, one line style per chromosome
            pts = [r for r in mine if r["chrom"] == c]
            if pts:
                ax.plot([float(r["distance"]) for r in pts], [float(r["ld"]) for r in pts],
                        color=colors[g]["color"], linestyle=LINESTYLES[i % len(LINESTYLES)], label=c)
        ax.set_xscale("log")
        ax.set_xlabel("Distance (bp)")
        ax.set_ylabel("r$^2$ minus permutation baseline")
        if mine:
            ax.legend(frameon=False, loc="best", title=colors[g]["label"])
        set_title(ax, f"LD decay, {colors[g]['label']}", cfg)
        save_figure(fig, figdir, f"ld_decay_{g}",
                    {"chrom": [r["chrom"] for r in mine], "distance": [r["distance"] for r in mine],
                     "ld": [r["ld"] for r in mine]}, cfg)
