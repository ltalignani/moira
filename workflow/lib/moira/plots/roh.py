"""FROH per group."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..figures import new_figure, read_colors, save_figure, set_title
from ..seeds import derive_seed, global_seed
from ..tables import read_tsv


def plot(cfg: dict, outdir: Path, colors_tsv: Path, figdir: Path) -> None:
    rows = read_tsv(outdir / "froh.tsv")
    colors = read_colors(colors_tsv)
    groups = sorted({r["group"] for r in rows})
    fig, ax = new_figure("single", height_mm=60)
    rng = np.random.default_rng(derive_seed(global_seed(cfg), "roh-figure-jitter"))  # legibility only
    for i, g in enumerate(groups):
        vals = [float(r["froh"]) for r in rows if r["group"] == g and r["froh"]]  # empty: undefined
        if vals:
            ax.boxplot([vals], positions=[i + 1], widths=0.6, showfliers=False,
                       medianprops={"color": "#000000"})
            ax.scatter(i + 1 + rng.uniform(-0.15, 0.15, len(vals)), vals, s=6,
                       color=colors[g]["color"], marker=colors[g]["marker"], zorder=3, linewidths=0)
    ax.set_xticks(range(1, len(groups) + 1))
    ax.set_xticklabels([colors[g]["label"] for g in groups])
    ax.set_ylabel("FROH (ROH length / callable length)")
    set_title(ax, "Runs of homozygosity", cfg)
    save_figure(fig, figdir, "roh_froh",
                {"code": [r["code"] for r in rows], "group": [r["group"] for r in rows],
                 "froh": [r["froh"] for r in rows]}, cfg)
