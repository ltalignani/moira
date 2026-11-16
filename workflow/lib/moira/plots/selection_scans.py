"""Between-group scan figures, one per statistic and contrast, along the genome.
XP-EHH (standardised, per SNP) points take the colour of the group with the
longer haplotypes (A above 0, B below). Hudson Fst and Dxy (per window) are
symmetric, pointing to neither group, so their points alternate two greys
between chromosomes instead of taking a group colour."""
from __future__ import annotations

from pathlib import Path

from ..figures import figure_name, new_figure, read_colors, save_figure, set_title
from ..groups import contrast_groups
from ..tables import read_tsv
from ..windowed_fst_dxy import ANALYSIS as WINDOWED
from ..xpehh import ANALYSIS as XPEHH
from .genome import GenomeAxis

GREYS = ("#4D4D4D", "#A6A6A6")  # alternating chromosome shades of the symmetric statistics


def _value(text: str) -> float | None:
    return float(text) if text != "" else None


def plot_xpehh(cfg: dict, tables: dict[str, Path], colors_tsv: Path, figdir: Path) -> None:
    axis = GenomeAxis(cfg, XPEHH.chromosomes(cfg))
    colors = read_colors(colors_tsv)
    for contrast, path in tables.items():
        a, b = contrast_groups(contrast)
        rows = [r for r in read_tsv(path) if r["chrom"] in axis.offsets and _value(r["xpehh"]) is not None]
        x = [axis.mb(r["chrom"], int(r["pos"])) for r in rows]
        y = [float(r["xpehh"]) for r in rows]
        fig, ax = new_figure("double", height_mm=55)
        for group, side in ((a, [v > 0 for v in y]), (b, [v <= 0 for v in y])):
            ax.scatter([xi for xi, s in zip(x, side) if s], [yi for yi, s in zip(y, side) if s], s=2, linewidths=0,
                       color=colors[group]["color"], label=f"Longer haplotypes in {colors[group]['label']}")
        ax.axhline(0, color="#000000", linewidth=0.4)
        axis.finish(ax)
        ax.set_ylabel("Standardised XP-EHH")
        ax.legend(frameon=False, loc="upper right", markerscale=3)
        set_title(ax, f"XP-EHH, {colors[a]['label']} vs {colors[b]['label']}", cfg)
        save_figure(fig, figdir, figure_name("xpehh", "scan", contrast),
                    {"chrom": [r["chrom"] for r in rows], "pos": [int(r["pos"]) for r in rows], "genome_mb": x,
                     "xpehh": y}, cfg)


def plot_windowed(cfg: dict, tables: dict[str, Path], colors_tsv: Path, figdir: Path) -> None:
    axis = GenomeAxis(cfg, WINDOWED.chromosomes(cfg))
    colors = read_colors(colors_tsv)
    for contrast, path in tables.items():
        a, b = contrast_groups(contrast)
        rows = read_tsv(path)
        for key, label in (("fst", "Hudson Fst"), ("dxy", "Dxy (per callable base)")):
            fig, ax = new_figure("double", height_mm=55)
            data = {"chrom": [], "start": [], "end": [], "genome_mb": [], key: []}
            for k, c in enumerate(axis.chroms):
                sub = [r for r in rows if r["chrom"] == c and _value(r[key]) is not None]
                x = [axis.mb(c, (int(r["start"]) + int(r["end"])) / 2) for r in sub]
                y = [float(r[key]) for r in sub]
                ax.scatter(x, y, s=2, linewidths=0, color=GREYS[k % 2])
                data["chrom"] += [c] * len(sub)
                data["start"] += [int(r["start"]) for r in sub]
                data["end"] += [int(r["end"]) for r in sub]
                data["genome_mb"] += x
                data[key] += y
            axis.finish(ax)
            ax.set_ylabel(label)
            set_title(ax, f"{label}, {colors[a]['label']} vs {colors[b]['label']}", cfg)
            save_figure(fig, figdir, figure_name("windowed_fst_dxy", key, contrast), data, cfg)
