"""Window distributions of pi, Watterson theta and Tajima's D per group."""
from __future__ import annotations

from pathlib import Path

from ..figures import new_figure, read_colors, save_figure, set_title
from ..pi_theta_tajima import STATS
from ..tables import read_tsv


def plot(cfg: dict, tables: list[Path], groups: list[str], colors_tsv: Path, figdir: Path) -> None:
    colors = read_colors(colors_tsv)
    data = {g: read_tsv(t) for g, t in zip(groups, tables)}
    labels = {"pi": "Nucleotide diversity (pi)", "theta": "Watterson theta", "tajima_d": "Tajima's D"}
    for stat in STATS:
        values = [[float(r[stat]) for r in data[g] if r[stat] != ""] for g in groups]
        fig, ax = new_figure("single", height_mm=60)
        present = [i for i, v in enumerate(values) if v]
        if present:
            bp = ax.boxplot([values[i] for i in present], positions=[i + 1 for i in present],
                            patch_artist=True, widths=0.6, flierprops={"markersize": 2})
            for patch, i in zip(bp["boxes"], present):
                patch.set_facecolor(colors[groups[i]]["color"])
                patch.set_linewidth(0.6)
            for med in bp["medians"]:
                med.set_color("#000000")
        ax.set_xticks(range(1, len(groups) + 1))
        ax.set_xticklabels([colors[g]["label"] for g in groups])
        ax.set_ylabel(labels[stat])
        set_title(ax, labels[stat], cfg)
        rows = [(g, r["chrom"], r["start"], r["end"], r[stat]) for g in groups for r in data[g]]
        save_figure(fig, figdir, f"pi_theta_tajima_{stat}",
                    {"group": [x[0] for x in rows], "chrom": [x[1] for x in rows], "start": [x[2] for x in rows],
                     "end": [x[3] for x in rows], stat: [x[4] for x in rows]}, cfg)
