"""Between-group scan figures, one per statistic and contrast, along the genome:
standardised XP-EHH per SNP (positive: longer haplotypes in the first group),
windowed Hudson Fst and Dxy."""
from __future__ import annotations

from pathlib import Path

from ..figures import new_figure, read_colors, save_figure, set_title
from ..tables import read_tsv
from ..windowed_fst_dxy import ANALYSIS as WINDOWED
from ..xpehh import ANALYSIS as XPEHH
from .genome import GenomeAxis

SHADES = ("#4D4D4D", "#A6A6A6")  # alternating chromosome shades (statistics, not groups)


def _labels(contrast: str, colors: dict) -> list[str]:
    return [colors[g]["label"] for g in contrast.split("_vs_")]


def _scatter(cfg, axis, rows, x_of, key, ylabel, title, name, figdir, columns=(), zero_line=False):
    fig, ax = new_figure("double", height_mm=55)
    data = {k: [] for k in ("chrom", *columns, "genome_mb", key)}
    for k, c in enumerate(axis.chroms):
        sub = [r for r in rows if r["chrom"] == c and r[key] != ""]
        x = [axis.mb(c, x_of(r)) for r in sub]
        y = [float(r[key]) for r in sub]
        ax.scatter(x, y, s=2, linewidths=0, color=SHADES[k % 2])
        data["chrom"] += [c] * len(sub)
        for col in columns:
            data[col] += [int(r[col]) for r in sub]
        data["genome_mb"] += x
        data[key] += y
    axis.finish(ax)
    if zero_line:
        ax.axhline(0, color="#000000", linewidth=0.4)
    ax.set_ylabel(ylabel)
    set_title(ax, title, cfg)
    save_figure(fig, figdir, name, data, cfg)


def plot_xpehh(cfg: dict, tables: dict[str, Path], colors_tsv: Path, figdir: Path) -> None:
    axis = GenomeAxis(cfg, XPEHH.chromosomes(cfg))
    colors = read_colors(colors_tsv)
    for contrast, path in tables.items():
        a, b = _labels(contrast, colors)
        _scatter(cfg, axis, read_tsv(path), lambda r: int(r["pos"]), "xpehh",
                 f"Standardised XP-EHH (> 0: {a})", f"XP-EHH, {a} vs {b}",
                 f"xpehh_{contrast}", figdir, columns=("pos",), zero_line=True)


def plot_windowed(cfg: dict, tables: dict[str, Path], colors_tsv: Path, figdir: Path) -> None:
    axis = GenomeAxis(cfg, WINDOWED.chromosomes(cfg))
    colors = read_colors(colors_tsv)
    for contrast, path in tables.items():
        a, b = _labels(contrast, colors)
        rows = read_tsv(path)
        for key, label in (("fst", "Hudson Fst"), ("dxy", "Dxy (per callable base)")):
            _scatter(cfg, axis, rows, lambda r: (int(r["start"]) + int(r["end"])) / 2, key, label,
                     f"{label}, {a} vs {b}", f"windowed_{key}_{contrast}", figdir,
                     columns=("start", "end"))
