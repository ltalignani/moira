"""ADMIXTURE figures: cross-validation error, its change with K, ancestry bars."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..admixture import ANALYSIS
from ..figures import OKABE_ITO, new_figure, read_colors, save_figure, set_title
from ..tables import read_tsv


def plot(cfg: dict, outdir: Path, colors_tsv: Path, figdir: Path) -> None:
    s = ANALYSIS.settings(cfg)
    cv = [r for r in read_tsv(outdir / "admixture_cv.tsv") if r["status"] == "ok"]
    ks = list(range(s["k_min"], s["k_max"] + 1))
    fig, ax = new_figure("single", height_mm=60)
    data = [[float(r["cv_error"]) for r in cv if int(r["K"]) == k] for k in ks]
    present = [(k, d) for k, d in zip(ks, data) if d]
    if present:
        ax.violinplot([d for _k, d in present], positions=[k for k, _d in present], showmedians=True)
        for k, d in present:
            ax.scatter([k] * len(d), d, s=3, color="#333333", zorder=3)
    ax.set_xticks(ks)
    ax.set_xlabel("K")
    ax.set_ylabel("Cross-validation error")
    set_title(ax, "ADMIXTURE cross-validation error", cfg)
    save_figure(fig, figdir, "admixture_cv_error",
                {"K": [r["K"] for r in cv], "subset": [r["subset"] for r in cv],
                 "replicate": [r["replicate"] for r in cv], "cv_error": [r["cv_error"] for r in cv]}, cfg)

    # change of the mean cross-validation error from the previous K
    means = {k: float(np.mean(d)) for k, d in zip(ks, data) if d}
    pairs = [(k, means[k] - means[k - 1]) for k in ks if k in means and k - 1 in means]
    fig, ax = new_figure("single", height_mm=60)
    if pairs:
        ax.bar([k for k, _d in pairs], [d for _k, d in pairs], color="#555555")
        ax.axhline(0, color="#000000", linewidth=0.6)
    ax.set_xticks(ks)
    ax.set_xlabel("K")
    ax.set_ylabel("Change in mean CV error from K-1")
    set_title(ax, "ADMIXTURE cross-validation error change", cfg)
    save_figure(fig, figdir, "admixture_cv_delta",
                {"K": [k for k, _d in pairs], "delta_mean_cv_error": [d for _k, d in pairs]}, cfg)

    labels = {g: v["label"] for g, v in read_colors(colors_tsv).items()}
    for k in ks:
        q = read_tsv(outdir / f"admixture_Q_K{k}.tsv")
        fig, ax = new_figure("double", height_mm=45)
        clusters = [f"Q{i}" for i in range(1, k + 1)]
        if not q:
            ax.text(0.5, 0.5, f"no successful ADMIXTURE run for K={k}", ha="center", va="center",
                    transform=ax.transAxes)
            ax.set_axis_off()
            save_figure(fig, figdir, f"admixture_q_K{k}", {"code": []}, cfg)
            continue
        # samples ordered by group, then by their main cluster
        q.sort(key=lambda r: (r["group"], -max(float(r[c]) for c in clusters)
                              if k == 1 else int(np.argmax([float(r[c]) for c in clusters]))))
        x = np.arange(len(q))
        bottom = np.zeros(len(q))
        for i, c in enumerate(clusters):
            h = np.array([float(r[c]) for r in q])
            ax.bar(x, h, bottom=bottom, width=1.0, color=OKABE_ITO[i % len(OKABE_ITO)], linewidth=0)
            bottom += h
        groups = [r["group"] for r in q]
        starts = [i for i in range(len(groups)) if i == 0 or groups[i] != groups[i - 1]]
        for i in starts[1:]:
            ax.axvline(i - 0.5, color="white", linewidth=0.8)
        ends = starts[1:] + [len(groups)]
        ax.set_xticks([(a + b - 1) / 2 for a, b in zip(starts, ends)])
        ax.set_xticklabels([labels.get(groups[a], groups[a]) for a in starts])
        ax.set_xlim(-0.5, len(q) - 0.5)
        ax.set_ylim(0, 1)
        ax.set_ylabel(f"Ancestry (K={k})")
        set_title(ax, f"ADMIXTURE K={k}", cfg)
        save_figure(fig, figdir, f"admixture_q_K{k}",
                    {"code": [r["code"] for r in q], "group": groups,
                     **{c: [r[c] for r in q] for c in clusters}}, cfg)
