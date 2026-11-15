"""GONE2 figures: Ne through time per group (mean and 95% t-interval) and an
overlay of all groups. Time in years when species.generation_time is set."""
from __future__ import annotations

import math
from pathlib import Path

from ..figures import new_figure, read_colors, save_figure, set_title
from ..tables import read_tsv


def _series(rows: list[dict], key: str) -> list[float]:
    return [float(r[key]) if r[key] != "" else math.nan for r in rows]


def _time(rows: list[dict]) -> tuple[list[float], str, str]:
    """(x values, axis label, column name): years when given, else generations."""
    if rows and rows[0]["years"] != "":
        return _series(rows, "years"), "Years ago", "years"
    return _series(rows, "generation"), "Generations ago", "generation"


def _draw(ax, rows: list[dict], color: str, label: str | None = None) -> None:
    x, _label, _col = _time(rows)
    ax.fill_between(x, _series(rows, "ne_ci_low"), _series(rows, "ne_ci_high"), color=color, alpha=0.25,
                    linewidth=0)
    ax.plot(x, _series(rows, "ne_mean"), color=color, linewidth=1.0, label=label)


def plot(cfg: dict, summaries: dict[str, Path], colors_tsv: Path, figdir: Path) -> None:
    colors = read_colors(colors_tsv)
    tables = {g: read_tsv(p) for g, p in summaries.items()}
    for g, rows in tables.items():
        fig, ax = new_figure("single", height_mm=60)
        _draw(ax, rows, colors[g]["color"])
        x, xlabel, col = _time(rows)
        ax.set_yscale("log")
        ax.set_xlabel(xlabel)
        ax.set_ylabel("Ne (mean and 95% t-interval)")
        set_title(ax, f"GONE2, {colors[g]['label']}", cfg)
        save_figure(fig, figdir, f"gone2_{g}",
                    {col: x, **{k: _series(rows, k) for k in ("ne_mean", "ne_ci_low", "ne_ci_high")}}, cfg)
    fig, ax = new_figure("single", height_mm=60)
    data: dict[str, list] = {"group": [], "time": [], "ne_mean": [], "ne_ci_low": [], "ne_ci_high": []}
    xlabel = "Generations ago"
    for g, rows in tables.items():
        _draw(ax, rows, colors[g]["color"], colors[g]["label"])
        x, xlabel, _col = _time(rows)
        data["group"] += [g] * len(rows)
        data["time"] += x
        for k in ("ne_mean", "ne_ci_low", "ne_ci_high"):
            data[k] += _series(rows, k)
    ax.set_yscale("log")
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Ne (mean and 95% t-interval)")
    if tables:
        ax.legend(frameon=False, loc="best")
    set_title(ax, "GONE2, all groups", cfg)
    save_figure(fig, figdir, "gone2_overlay", data, cfg)
