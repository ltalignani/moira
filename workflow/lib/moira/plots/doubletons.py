"""Doubleton-sharing heatmap."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..figures import heatmap, read_colors, save_figure, set_title
from ..tables import read_tsv


def plot(cfg: dict, outdir: Path, colors_tsv: Path, figdir: Path) -> None:
    rows = read_tsv(outdir / "doubletons.tsv")
    groups = sorted({r["group1"] for r in rows})
    by = {(r["group1"], r["group2"]): r for r in rows}
    labels = {g: v["label"] for g, v in read_colors(colors_tsv).items()}
    m = np.array([[float(by[(a, b)]["mean_shared"] or "nan") for b in groups] for a in groups])
    notes = [[f"{m[i, j]:.1f}" for j in range(len(groups))] for i in range(len(groups))]
    fig, ax = heatmap(m, groups, labels, "Shared doubletons per pair of individuals", notes)
    set_title(ax, "Doubleton sharing", cfg)
    save_figure(fig, figdir, "doubletons_heatmap",
                {"group1": [r["group1"] for r in rows], "group2": [r["group2"] for r in rows],
                 "mean_shared": [r["mean_shared"] for r in rows], "se": [r["se"] for r in rows],
                 "n_pairs": [r["n_pairs"] for r in rows]}, cfg)
