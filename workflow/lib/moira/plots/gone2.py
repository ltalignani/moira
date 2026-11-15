"""GONE2 figures: Ne through time per group (mean and 95% t-interval of the
independent runs, or median of the full-data runs and 95% block-bootstrap
interval) and an overlay of all groups. Time in years when
species.generation_time is set."""
from __future__ import annotations

import math
from pathlib import Path

from ..figures import new_figure, read_colors, save_figure, set_title
from ..gone2 import ANALYSIS
from ..tables import read_tsv

# by the summary's `interval` column (moira.gone2.INTERVALS)
NE_LABELS = {"t-interval": "Ne (mean, 95% t-interval)", "bootstrap percentiles": "Ne (median, 95% bootstrap interval)"}
MIXED_LABEL = "Ne (95% interval, see each group)"
SERIES = ("ne", "ne_low", "ne_high")


def _series(rows: list[dict], key: str) -> list[float]:
    return [float(r[key]) if r[key] != "" else math.nan for r in rows]


def _time_column(rows: list[dict]) -> str:
    """"years" when a generation time was given, else "generation"."""
    return "years" if rows and rows[0]["years"] != "" else "generation"


def _draw(ax, rows: list[dict], color: str, label: str | None = None) -> None:
    x = _series(rows, _time_column(rows))
    ax.fill_between(x, _series(rows, "ne_low"), _series(rows, "ne_high"), color=color, alpha=0.25, linewidth=0)
    ax.plot(x, _series(rows, "ne"), color=color, linewidth=1.0, label=label)


def _label(*tables: list[dict]) -> str:
    kinds = {r["interval"] for rows in tables for r in rows}
    return NE_LABELS[kinds.pop()] if len(kinds) == 1 else MIXED_LABEL


def _finish(ax, time_column: str, title: str, cfg: dict, label: str) -> None:
    ax.set_yscale("log")
    ax.set_xlabel("Years ago" if time_column == "years" else "Generations ago")
    ax.set_ylabel(label)
    set_title(ax, title, cfg)


def plot(cfg: dict, summaries: dict[str, Path], colors_tsv: Path, figdir: Path) -> None:
    colors = read_colors(colors_tsv)
    tables = {g: read_tsv(p) for g, p in summaries.items()}
    for g, rows in tables.items():
        col = _time_column(rows)
        fig, ax = new_figure("single", height_mm=60)
        _draw(ax, rows, colors[g]["color"])
        _finish(ax, col, f"GONE2, {colors[g]['label']}", cfg, _label(rows))
        save_figure(fig, figdir, f"gone2_{g}", {col: _series(rows, col), **{k: _series(rows, k) for k in SERIES}},
                    cfg)
    col = _time_column(next(iter(tables.values()), []))
    fig, ax = new_figure("single", height_mm=60)
    data: dict[str, list] = {"group": [], col: [], **{k: [] for k in SERIES}}
    for g, rows in tables.items():
        _draw(ax, rows, colors[g]["color"], colors[g]["label"])
        data["group"] += [g] * len(rows)
        data[col] += _series(rows, col)
        for k in SERIES:
            data[k] += _series(rows, k)
    if tables:
        ax.legend(frameon=False, loc="best")
    _finish(ax, col, "GONE2, all groups", cfg, _label(*tables.values()))
    save_figure(fig, figdir, "gone2_overlay", data, cfg)


def plot_robustness(cfg: dict, table: Path, summaries: dict[str, Path], colors_tsv: Path,
                    figdir: Path) -> None:
    """Per group: Ne (estimate and interval, log, left axis) and G (right axis, markers joined
    by a dashed line, since the curve is interpolated across sparse bins), with the
    reliability thresholds. The main GONE2 figures stay unshaded."""
    low, high = ANALYSIS.settings(cfg)["g_thresholds"]
    colors = read_colors(colors_tsv)
    g_rows = read_tsv(table)
    for g, path in summaries.items():
        ne_rows = read_tsv(path)
        col = _time_column(ne_rows)
        mine = [r for r in g_rows if r["group"] == g]
        fig, ax = new_figure("single", height_mm=60)
        _draw(ax, ne_rows, colors[g]["color"])
        ax2 = ax.twinx()
        x = _series(mine, col)
        ax2.plot(x, _series(mine, "g"), color="#000000", linestyle="--", linewidth=0.8, marker="o",
                 markersize=2.5)
        ax2.axhline(low, color="#D55E00", linestyle=":", linewidth=0.8)
        ax2.axhline(high, color="#777777", linestyle=":", linewidth=0.8)
        ax2.set_ylim(bottom=0)
        ax2.set_ylabel(f"G (dotted: {low:g}, {high:g})")
        _finish(ax, col, f"GONE2 robustness, {colors[g]['label']}", cfg, _label(ne_rows))
        save_figure(fig, figdir, f"gone2_robustness_{g}",
                    {col: x, **{k: _series(mine, k) for k in ("g", "g_low", "g_high")},
                     "reliability": [r["reliability"] for r in mine]}, cfg)
