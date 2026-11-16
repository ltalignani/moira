"""Shared figure foundations: one style, one group-to-colour mapping, one way
to save figures (png + pdf at 900 dpi by default) with a data table beside
each. Every figure rule uses this module; no composite figures."""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

from .config import ConfigError

# Okabe-Ito colour-blind-safe palette (blue first, black last)
OKABE_ITO = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#56B4E9", "#CC79A7", "#F0E442", "#000000"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*", "<", ">", "h", "p"]
WIDTHS_MM = {"single": 89, "double": 183}
HEX = re.compile(r"^#[0-9A-Fa-f]{6}$")
NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9.\-]*(_[A-Za-z0-9.\-]+)*$")


def fig_cfg(cfg: dict) -> dict:
    return {"formats": ["png", "pdf"], "dpi": 900, "title": False, **(cfg.get("figures") or {})}


def assign_colors(groups, overrides: dict | None = None) -> dict[str, dict]:
    """group -> {color, marker}. Alphabetical order; the first 8 groups get
    distinct palette colours, later ones reuse the palette with another
    marker so (colour, marker) pairs stay unique."""
    overrides = overrides or {}
    out = {}
    for i, g in enumerate(sorted(groups)):
        out[g] = {"color": overrides.get(g, OKABE_ITO[i % len(OKABE_ITO)]),
                  "marker": MARKERS[(i // len(OKABE_ITO)) % len(MARKERS)]}
    return out


def validate_figure_cfg(cfg: dict, groups, columns) -> None:
    f = cfg.get("figures") or {}
    problems = []
    for key in ("colors", "labels"):
        for g in f.get(key, {}) or {}:
            if g not in groups:
                problems.append(f"figures.{key}: unknown group '{g}' (groups: {', '.join(sorted(groups))})")
    for g, c in (f.get("colors") or {}).items():
        if not HEX.match(str(c)):
            problems.append(f"figures.colors.{g}: '{c}' is not a #RRGGBB colour")
    for key in ("color_by", "shape_by"):
        if f.get(key) and f[key] not in columns:
            problems.append(f"figures.{key}: column '{f[key]}' is not in the sample metadata table")
    if problems:
        raise ConfigError("Invalid Moira configuration:\n  - " + "\n  - ".join(problems))


def write_colors(cfg: dict, groups, out: Path) -> None:
    f = cfg.get("figures") or {}
    m = assign_colors(groups, f.get("colors"))
    labels = f.get("labels") or {}
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as fh:
        fh.write("group\tcolor\tmarker\tlabel\n")
        fh.writelines(f"{g}\t{m[g]['color']}\t{m[g]['marker']}\t{labels.get(g, g)}\n" for g in sorted(groups))


def read_colors(path: Path) -> dict[str, dict]:
    with open(path, newline="") as fh:
        return {r["group"]: r for r in csv.DictReader(fh, delimiter="\t")}


def figure_name(analysis: str, what: str, group_or_contrast: str | None = None) -> str:
    """analysis_what[_group-or-contrast]; no spaces or odd characters."""
    parts = [analysis, what] + ([group_or_contrast] if group_or_contrast else [])
    for p in parts:
        if not re.match(r"^[A-Za-z0-9][A-Za-z0-9._-]*$", p):
            raise ValueError(f"invalid figure name part: {p!r}")
    return "_".join(parts)


def apply_style() -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 8, "xtick.labelsize": 6,
        "ytick.labelsize": 6, "legend.fontsize": 6, "axes.linewidth": 0.6,
        "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 0.9,
        "savefig.bbox": None, "pdf.fonttype": 42, "svg.fonttype": "none",
    })


def new_figure(width: str = "single", height_mm: float = 70, **subplots_kw):
    """Figure at a reference width ('single' 89 mm or 'double' 183 mm)."""
    apply_style()
    import matplotlib.pyplot as plt
    w = WIDTHS_MM[width] / 25.4
    return plt.subplots(figsize=(w, height_mm / 25.4), **subplots_kw)


def set_title(ax, text: str, cfg: dict) -> None:
    if fig_cfg(cfg)["title"]:
        ax.set_title(text)


def set_figure_title(fig, text: str, cfg: dict) -> None:
    """Title over all the panels of a figure (same switch as set_title)."""
    if fig_cfg(cfg)["title"]:
        fig.suptitle(text)


def save_figure(fig, outdir: Path, name: str, data, cfg: dict) -> list[Path]:
    """Save `name` in the configured formats plus its data table (csv)."""
    f = fig_cfg(cfg)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    written = []
    for fmt in f["formats"]:
        path = outdir / f"{name}.{fmt}"
        fig.savefig(path, dpi=f["dpi"], format=fmt)
        written.append(path)
    table = outdir / f"{name}.csv"
    if hasattr(data, "to_csv"):
        data.to_csv(table, index=False)
    else:
        cols = list(data)
        with open(table, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(cols)
            w.writerows(zip(*(data[c] for c in cols)))
    written.append(table)
    import matplotlib.pyplot as plt
    plt.close(fig)
    return written


# colour-blind-safe sequential colour map for continuous values (heatmaps)
SEQUENTIAL_CMAP = "viridis"


def heatmap(values, groups: list[str], labels: dict[str, str], colorbar_label: str,
            annotations: list[list[str]] | None = None):
    """Group x group heatmap (NaN cells left blank); annotations[i][j] is
    written in cell (i, j). Returns the figure, to be saved with save_figure."""
    import numpy as np

    m = np.asarray(values, dtype=float)
    fig, ax = new_figure("single", height_mm=80)
    im = ax.imshow(m, cmap=SEQUENTIAL_CMAP, vmin=0)
    top = np.nanmax(m) if np.isfinite(m).any() else 0
    import matplotlib.pyplot as plt
    small = plt.rcParams["xtick.labelsize"] - 1
    for i in range(len(groups)):
        for j in range(len(groups)):
            if annotations and annotations[i][j] and not np.isnan(m[i, j]):
                ax.text(j, i, annotations[i][j], ha="center", va="center", fontsize=small,
                        color="white" if m[i, j] < top * 0.6 else "black")
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([labels.get(g, g) for g in groups], rotation=45, ha="right")
    ax.set_yticks(range(len(groups)))
    ax.set_yticklabels([labels.get(g, g) for g in groups])
    fig.colorbar(im, ax=ax, label=colorbar_label, shrink=0.8)
    return fig, ax


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["colors"])
    ap.add_argument("--config-json", required=True)
    ap.add_argument("--samples", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args(argv)
    cfg = json.loads(a.config_json)
    rows = [l.rstrip("\n").split("\t") for l in a.samples.read_text().splitlines()[1:] if l]
    write_colors(cfg, sorted({r[2] for r in rows}), a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
