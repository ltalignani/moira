"""Pairwise Hudson Fst heatmap."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..figures import heatmap, read_colors, save_figure, set_title
from ..tables import read_tsv


def plot(cfg: dict, outdir: Path, colors_tsv: Path, figdir: Path) -> None:
    rows = read_tsv(outdir / "fst.tsv")
    zrows = {r["group"]: r for r in read_tsv(outdir / "fst_zscore.tsv")}
    serows = {r["group"]: r for r in read_tsv(outdir / "fst_se.tsv")}
    groups = [r["group"] for r in rows]
    labels = {g: v["label"] for g, v in read_colors(colors_tsv).items()}
    m = np.array([[float(r[b]) if r[b] else np.nan for b in groups] for r in rows])
    notes = [[(f"{m[i, j]:.3f}" + (f"\nz={float(zrows[a][b]):.1f}" if zrows[a][b] else "")) if i != j else ""
              for j, b in enumerate(groups)] for i, a in enumerate(groups)]
    fig, ax = heatmap(m, groups, labels, "Hudson Fst", notes)
    set_title(ax, "Pairwise Hudson Fst", cfg)
    pairs_ = [(a, b) for a in groups for b in groups if a != b]
    save_figure(fig, figdir, "fst_heatmap",
                {"group1": [a for a, _b in pairs_], "group2": [b for _a, b in pairs_],
                 "fst": [rows[groups.index(a)][b] for a, b in pairs_],
                 "se": [serows[a][b] for a, b in pairs_], "z": [zrows[a][b] for a, b in pairs_]}, cfg)
