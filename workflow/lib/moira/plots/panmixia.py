"""Panmixia test figures, per pair: the permutation null with the observed
statistic and its bootstrap interval; the folded joint spectrum against its
panmictic expectation with the residuals; the distribution of the residuals."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from ..figures import new_figure, read_colors, save_figure, set_figure_title, set_title
from ..groups import contrast_groups
from ..tables import read_tsv

RESIDUAL_RANGE = 3  # colour scale of the residuals, in standard units


def _value(text: str) -> float:
    """A spectrum table value; empty (no residual) is NaN."""
    return float(text) if text != "" else math.nan


def _grid(cells: list[dict], key: str, n_a: int, n_b: int) -> np.ndarray:
    out = np.full((n_a + 1, n_b + 1), np.nan)
    for c in cells:
        out[int(c["i"]), int(c["j"])] = _value(c[key])
    return out


def _null(cfg, row, null, pair_label, figdir, contrast):
    values = [float(r["chi2"]) for r in null]
    chi2, low, high = float(row["chi2"]), float(row["chi2_low"]), float(row["chi2_high"])
    fig, ax = new_figure("single", height_mm=60)
    ax.hist(values, bins=min(30, max(10, len(values) // 10)), color="0.7", edgecolor="white", linewidth=0.3,
            label="Permutations")
    ax.axvspan(low, high, color="#D55E00", alpha=0.15, linewidth=0, label="Observed, 95% bootstrap")
    ax.axvline(chi2, color="#D55E00", linewidth=1.2, label="Observed")
    ax.set_xlabel("Chi-squared statistic")
    ax.set_ylabel("Permutations")
    ax.text(0.98, 0.95, f"p = {float(row['p_value']):.3g}", transform=ax.transAxes, ha="right", va="top")
    ax.legend(frameon=False, loc="upper left")
    set_title(ax, f"Panmixia test, {pair_label}", cfg)
    save_figure(fig, figdir, f"panmixia_null_{contrast}", {"permutation": [int(r["permutation"]) for r in null],
                                                           "chi2": values}, cfg)


def _comparison(cfg, cells, n_a, n_b, labels, pair_label, figdir, contrast):
    from matplotlib.colors import LogNorm

    obs, exp, res = (_grid(cells, k, n_a, n_b) for k in ("observed", "expected", "residual"))
    positive = np.concatenate([obs[obs > 0], exp[exp > 0]])
    norm = LogNorm(vmin=max(positive.min(), 0.1), vmax=positive.max()) if len(positive) else None
    fig, axes = new_figure("double", height_mm=60, ncols=3)
    for ax, grid, title in ((axes[0], obs, "Data"), (axes[1], exp, "Panmictic expectation")):
        mesh = ax.pcolormesh(np.ma.masked_less_equal(np.nan_to_num(grid), 0), norm=norm, cmap="viridis")
        ax.set_title(title)
    fig.colorbar(mesh, ax=axes[:2], label="Sites", shrink=0.8)
    mesh = axes[2].pcolormesh(np.ma.masked_invalid(res), cmap="RdBu_r", vmin=-RESIDUAL_RANGE, vmax=RESIDUAL_RANGE)
    axes[2].set_title("Residuals")
    fig.colorbar(mesh, ax=axes[2], label="Anscombe residual", shrink=0.8)
    for ax in axes:
        ax.set_xlabel(f"Minor allele count, {labels[1]}")
        ax.set_ylabel(f"Minor allele count, {labels[0]}")
        ax.set_aspect("equal")
    set_figure_title(fig, f"Joint spectrum, {pair_label}", cfg)
    save_figure(fig, figdir, f"panmixia_comparison_{contrast}",
                {k: [c[k] for c in cells] for k in ("i", "j", "observed", "expected", "residual")}, cfg)


def _residuals(cfg, cells, pair_label, figdir, contrast):
    res = np.array([_value(c["residual"]) for c in cells])
    res = res[np.isfinite(res)]
    fig, ax = new_figure("single", height_mm=60)
    ax.hist(res, bins=30, density=True, color="0.7", edgecolor="white", linewidth=0.3)
    if len(res) > 1:
        mu, sd = float(res.mean()), float(res.std(ddof=1))
        if sd > 0:
            x = np.linspace(res.min(), res.max(), 200)
            ax.plot(x, np.exp(-0.5 * ((x - mu) / sd) ** 2) / (sd * math.sqrt(2 * math.pi)), color="#0072B2",
                    linewidth=1.0, label=f"Normal (mean {mu:.2f}, sd {sd:.2f})")
            ax.legend(frameon=False, loc="upper left")
    ax.set_xlabel("Anscombe residual")
    ax.set_ylabel("Density")
    set_title(ax, f"Residuals, {pair_label}", cfg)
    save_figure(fig, figdir, f"panmixia_residuals_{contrast}", {"residual": res.tolist()}, cfg)


def plot(cfg: dict, contrasts: list[str], outdir: Path, colors_tsv: Path, figdir: Path) -> None:
    colors = read_colors(colors_tsv)
    summary = {r["contrast"]: r for r in read_tsv(Path(outdir) / "panmixia.tsv")}
    for c in contrasts:
        row = summary[c]
        labels = [colors[g]["label"] for g in contrast_groups(c)]
        pair_label = " vs ".join(labels)
        cells = read_tsv(Path(outdir) / f"{c}.spectrum.tsv")
        _null(cfg, row, read_tsv(Path(outdir) / f"{c}.null.tsv"), pair_label, figdir, c)
        _comparison(cfg, cells, int(row["n_a"]), int(row["n_b"]), labels, pair_label, figdir, c)
        _residuals(cfg, cells, pair_label, figdir, c)
