"""Stairway Plot 2 figures, drawn by Moira (not Stairpainter): Ne through time per
group (median and 95% band, log Ne, years on a log or linear axis), an overlay of
all groups with their bands, and the projected site frequency spectrum per group."""
from __future__ import annotations

from pathlib import Path

from ..figures import new_figure, read_colors, save_figure, set_title
from ..stairway import ANALYSIS
from ..tables import read_tsv

SERIES = ("ne", "ne_low", "ne_high")


def _rows(path: Path) -> list[dict[str, float]]:
    """Summary rows on a positive time axis (Stairway's first row sits at time ~0)."""
    rows = [{k: float(v) for k, v in r.items()} for r in read_tsv(path)]
    return [r for r in rows if r["year"] > 1e-50]


def _draw(ax, rows: list[dict], color: str, label: str | None = None) -> None:
    x = [r["year"] for r in rows]
    ax.fill_between(x, [r["ne_low"] for r in rows], [r["ne_high"] for r in rows], color=color, alpha=0.25,
                    linewidth=0)
    ax.plot(x, [r["ne"] for r in rows], color=color, linewidth=1.0, label=label)


def _finish(ax, cfg: dict, title: str) -> None:
    ax.set_yscale("log")
    ax.set_xscale(ANALYSIS.settings(cfg)["time_scale"])
    ax.set_xlabel("Years ago")
    ax.set_ylabel("Ne (median, 95% interval)")
    set_title(ax, title, cfg)


def _data(rows: list[dict]) -> dict[str, list]:
    return {"year": [r["year"] for r in rows], **{k: [r[k] for r in rows] for k in SERIES}}


def plot(cfg: dict, summaries: dict[str, Path], spectra: dict[str, Path], colors_tsv: Path, figdir: Path) -> None:
    colors = read_colors(colors_tsv)
    tables = {g: _rows(p) for g, p in summaries.items()}
    for g, rows in tables.items():
        fig, ax = new_figure("single", height_mm=60)
        _draw(ax, rows, colors[g]["color"])
        _finish(ax, cfg, f"Stairway Plot 2, {colors[g]['label']}")
        save_figure(fig, figdir, f"stairway_plot_{g}", _data(rows), cfg)
    fig, ax = new_figure("single", height_mm=60)
    data: dict[str, list] = {"group": [], "year": [], **{k: [] for k in SERIES}}
    for g, rows in tables.items():
        _draw(ax, rows, colors[g]["color"], colors[g]["label"])
        data["group"] += [g] * len(rows)
        for k, v in _data(rows).items():
            data[k] += v
    if tables:
        ax.legend(frameon=False, loc="best")
    _finish(ax, cfg, "Stairway Plot 2, all groups")
    save_figure(fig, figdir, "stairway_plot_overlay", data, cfg)
    for g, path in spectra.items():
        rows = read_tsv(path)
        bins = [int(r["bin"]) for r in rows]
        sites = [float(r["sites"]) for r in rows]
        folded = rows[0]["folded"] == "True"
        fig, ax = new_figure("single", height_mm=60)
        ax.bar(bins, sites, color=colors[g]["color"], width=0.8)
        ax.set_xlabel(("Minor" if folded else "Derived") + f" allele count (n = {rows[0]['n']})")
        ax.set_ylabel("Sites")
        set_title(ax, f"{'Folded' if folded else 'Unfolded'} SFS, {colors[g]['label']}", cfg)
        save_figure(fig, figdir, f"stairway_plot_spectrum_{g}", {"bin": bins, "sites": sites}, cfg)
