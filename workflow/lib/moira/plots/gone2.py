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
