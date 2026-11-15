"""GONE2 figures: Ne through time per group (mean and 95% t-interval) and an
overlay of all groups. Time in years when species.generation_time is set."""
from __future__ import annotations

import math
from pathlib import Path

from ..figures import new_figure, read_colors, save_figure, set_title
from ..tables import read_tsv

NE_LABEL = "Ne (mean, 95% t-interval)"
SERIES = ("ne_mean", "ne_ci_low", "ne_ci_high")


def _series(rows: list[dict], key: str) -> list[float]:
    return [float(r[key]) if r[key] != "" else math.nan for r in rows]


def _time_column(rows: list[dict]) -> str:
    """"years" when a generation time was given, else "generation"."""
    return "years" if rows and rows[0]["years"] != "" else "generation"


def _draw(ax, rows: list[dict], color: str, label: str | None = None) -> None:
    x = _series(rows, _time_column(rows))
    ax.fill_between(x, _series(rows, "ne_ci_low"), _series(rows, "ne_ci_high"), color=color, alpha=0.25,
                    linewidth=0)
    ax.plot(x, _series(rows, "ne_mean"), color=color, linewidth=1.0, label=label)


def _finish(ax, time_column: str, title: str, cfg: dict) -> None:
    ax.set_yscale("log")
    ax.set_xlabel("Years ago" if time_column == "years" else "Generations ago")
    ax.set_ylabel(NE_LABEL)
    set_title(ax, title, cfg)


def plot(cfg: dict, summaries: dict[str, Path], colors_tsv: Path, figdir: Path) -> None:
    colors = read_colors(colors_tsv)
    tables = {g: read_tsv(p) for g, p in summaries.items()}
    for g, rows in tables.items():
        col = _time_column(rows)
        fig, ax = new_figure("single", height_mm=60)
        _draw(ax, rows, colors[g]["color"])
        _finish(ax, col, f"GONE2, {colors[g]['label']}", cfg)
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
    _finish(ax, col, "GONE2, all groups", cfg)
    save_figure(fig, figdir, "gone2_overlay", data, cfg)


def plot_robustness(cfg: dict, table: Path, summaries: dict[str, Path], colors_tsv: Path, figdir: Path) -> None:
    """Per group: Ne (mean and interval, log, left axis) and G (right axis, markers joined
    by a dashed line, since the curve is interpolated across sparse bins), with the
    reliability thresholds. The main GONE2 figures stay unshaded."""
    from ..gone2 import ANALYSIS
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
        ax2.plot(x, _series(mine, "g_mean"), color="#000000", linestyle="--", linewidth=0.8, marker="o",
                 markersize=2.5)
        ax2.axhline(low, color="#D55E00", linestyle=":", linewidth=0.8)
        ax2.axhline(high, color="#777777", linestyle=":", linewidth=0.8)
        ax2.set_ylim(bottom=0)
        ax2.set_ylabel(f"G (dotted: {low:g}, {high:g})")
        _finish(ax, col, f"GONE2 robustness, {colors[g]['label']}", cfg)
        save_figure(fig, figdir, f"gone2_robustness_{g}",
                    {col: x, **{k: _series(mine, k) for k in ("g_mean", "g_ci_low", "g_ci_high")},
                     "reliability": [r["reliability"] for r in mine]}, cfg)
