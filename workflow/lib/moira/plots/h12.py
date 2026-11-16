"""H12 along the genome, one figure per group: the analysed chromosomes end to
end, alternating two shades of the group colour."""
from __future__ import annotations

from pathlib import Path

from ..figures import figure_name, new_figure, read_colors, save_figure, set_title
from ..h12 import ANALYSIS
from ..tables import read_tsv
from .genome import GenomeAxis, shades


def plot(cfg: dict, tables: dict[str, Path], colors_tsv: Path, figdir: Path) -> None:
    colors = read_colors(colors_tsv)
    axis = GenomeAxis(cfg, ANALYSIS.chromosomes(cfg))
    for g, path in tables.items():
        rows = read_tsv(path)
        two_shades = shades(colors[g]["color"])
        fig, ax = new_figure("double", height_mm=55)
        data = {"chrom": [], "start": [], "end": [], "genome_mb": [], "h12": []}
        for k, c in enumerate(axis.chroms):
            sub = [r for r in rows if r["chrom"] == c]
            x = [axis.mb(c, (int(r["start"]) + int(r["end"])) / 2) for r in sub]
            y = [float(r["h12"]) for r in sub]
            ax.scatter(x, y, s=3, linewidths=0, color=two_shades[k % 2])
            data["chrom"] += [c] * len(sub)
            data["start"] += [int(r["start"]) for r in sub]
            data["end"] += [int(r["end"]) for r in sub]
            data["genome_mb"] += x
            data["h12"] += y
        axis.finish(ax)
        ax.set_ylim(0, 1)
        ax.set_ylabel("H12")
        set_title(ax, f"H12, {colors[g]['label']}", cfg)
        save_figure(fig, figdir, figure_name("h12", "scan", g), data, cfg)
