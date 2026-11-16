"""H12 along the genome, one figure per group: the analysed chromosomes end to
end (lengths from the reference index), alternating two shades of the group
colour, position in Mb."""
from __future__ import annotations

from pathlib import Path

from ..figures import new_figure, read_colors, save_figure, set_title
from ..h12 import ANALYSIS
from ..inputcheck import chromosome_lengths
from ..tables import read_tsv


def _offsets(cfg: dict) -> tuple[dict[str, int], int]:
    """Start of each analysed chromosome on the genome axis, and the total length."""
    lengths = chromosome_lengths(cfg)
    offsets, total = {}, 0
    for c in ANALYSIS.chromosomes(cfg):
        offsets[c] = total
        total += lengths[c]
    return offsets, total


def plot(cfg: dict, tables: dict[str, Path], colors_tsv: Path, figdir: Path) -> None:
    from matplotlib.colors import to_rgb

    colors = read_colors(colors_tsv)
    offsets, total = _offsets(cfg)
    chroms = list(offsets)
    for g, path in tables.items():
        rows = read_tsv(path)
        base = to_rgb(colors[g]["color"])
        light = tuple(0.55 * c + 0.45 for c in base)
        fig, ax = new_figure("double", height_mm=55)
        data = {"chrom": [], "start": [], "end": [], "genome_mb": [], "h12": []}
        for k, c in enumerate(chroms):
            sub = [r for r in rows if r["chrom"] == c]
            x = [(offsets[c] + (int(r["start"]) + int(r["end"])) / 2) / 1e6 for r in sub]
            y = [float(r["h12"]) for r in sub]
            ax.scatter(x, y, s=3, linewidths=0, color=base if k % 2 == 0 else light)
            for r, xi, yi in zip(sub, x, y):
                data["chrom"].append(c)
                data["start"].append(int(r["start"]))
                data["end"].append(int(r["end"]))
                data["genome_mb"].append(xi)
                data["h12"].append(yi)
        ax.set_xticks([(offsets[c] + (offsets[chroms[i + 1]] if i + 1 < len(chroms) else total)) / 2e6
                       for i, c in enumerate(chroms)])
        ax.set_xticklabels(chroms)
        ax.set_xlim(0, total / 1e6)
        ax.set_ylim(0, 1)
        ax.set_xlabel("Genome position (chromosomes end to end)")
        ax.set_ylabel("H12")
        set_title(ax, f"H12, {colors[g]['label']}", cfg)
        save_figure(fig, figdir, f"h12_{g}", data, cfg)
