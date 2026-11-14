"""Pi, Watterson theta and Tajima's D per group and chromosome (scikit-allel2).

Input: the group multiallelic stage (masked with the group callable mask).
Windows hold `window_bp` callable bases each (built on callable sites, the
incomplete last window dropped); without a mask they are plain genomic windows
and the chromosome length is the denominator. Tajima's D is the library's.
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

from .config import ConfigError
from .inputcheck import _read_fai
from .mask import load_bool_array

DEFAULTS = {"window_bp": 20_000}
STATS = ("pi", "theta", "tajima_d")


def settings(cfg: dict) -> dict:
    return {**DEFAULTS, **((cfg.get("params") or {}).get("pi_theta_tajima") or {})}


def selected_chromosomes(cfg: dict) -> list[str]:
    chroms = cfg["genome"]["chromosomes"]
    return settings(cfg).get("chromosomes") or [c for c, v in chroms.items() if v["type"] == "autosome"]


def validate(cfg: dict) -> None:
    s, problems = settings(cfg), []
    w = s["window_bp"]
    if not isinstance(w, int) or isinstance(w, bool) or w < 1:
        problems.append(f"params.pi_theta_tajima.window_bp: must be a positive integer (got {w!r})")
    for c in s.get("chromosomes") or []:
        if c not in cfg["genome"]["chromosomes"]:
            problems.append(f"params.pi_theta_tajima.chromosomes: '{c}' is not in genome.chromosomes")
    rs = s.get("region_set")
    if rs and rs not in (cfg.get("regions") or {}):
        problems.append(f"params.pi_theta_tajima.region_set: unknown region set '{rs}'")
    if problems:
        raise ConfigError("Invalid Moira configuration:\n  - " + "\n  - ".join(problems))


def allele_counts(bcf: Path) -> tuple[np.ndarray, np.ndarray]:
    """Positions and allele counts (REF first) of the group stage, from its AN/AC
    tags, read line by line from bcftools."""
    pos, rows = [], []
    with subprocess.Popen(["bcftools", "query", "-f", "%POS\t%AN\t%AC\n", str(bcf)],
                          stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            p, an, ac = line.rstrip("\n").split("\t")
            alt = [int(x) for x in ac.split(",")]
            pos.append(int(p))
            rows.append((int(an) - sum(alt), *alt))
    if proc.returncode != 0:
        raise RuntimeError(f"bcftools query failed on {bcf}")
    width = max((len(r) for r in rows), default=2)
    ac = np.zeros((len(rows), width), dtype="i4")
    for i, r in enumerate(rows):
        ac[i, :len(r)] = r
    return np.asarray(pos, dtype="i8"), ac


def callable_windows(accessible: np.ndarray, size: int) -> np.ndarray:
    """[start, end] (1-based, inclusive) windows of `size` callable bases each."""
    import allel2

    pos_acc = np.nonzero(accessible)[0] + 1
    if len(pos_acc) < size:
        return np.zeros((0, 2), dtype="i8")
    return np.asarray(allel2.moving_statistic(pos_acc, lambda v: [v[0], v[-1]], size=size), dtype="i8")


def genomic_windows(length: int, size: int) -> np.ndarray:
    """[start, end] windows of `size` bases; the incomplete last window is dropped,
    as with callable windows."""
    starts = np.arange(1, length - size + 2, size)
    return np.column_stack([starts, starts + size - 1]).astype("i8")


def compute(cfg: dict, chrom: str, bcf: Path, mask: Path | None, out: Path) -> None:
    import allel2

    s = settings(cfg)
    length = _read_fai(Path(cfg["input"]["reference"]))[chrom]
    accessible = load_bool_array(mask, length, chrom) if mask else None
    rs = s.get("region_set")
    if rs:
        inside = np.zeros(length, dtype=bool)
        for r in cfg["regions"][rs]:
            if r["chrom"] == chrom:
                inside[r["start"] - 1:r["end"]] = True
        accessible = inside if accessible is None else accessible & inside
    pos, ac = allele_counts(bcf)
    size = s["window_bp"]
    windows = callable_windows(accessible, size) if accessible is not None else genomic_windows(length, size)
    cols = ["chrom", "start", "end", "n_bases", "n_variants", *STATS]
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        if len(windows) == 0:
            print(f"WARNING: pi_theta_tajima: {chrom} has fewer than {size} callable bases; no window",
                  file=sys.stderr)
            return
        if len(pos) == 0:  # no variant in this group and chromosome: no diversity, D undefined
            n_bases = np.array([accessible[a - 1:b].sum() if accessible is not None else b - a + 1
                                for a, b in windows])
            counts = np.zeros(len(windows), dtype=int)
            pi, theta = np.zeros(len(windows)), np.zeros(len(windows))
            d = np.full(len(windows), np.nan)
        else:
            pi, _w, n_bases, counts = allel2.windowed_diversity(pos, ac, windows=windows, is_accessible=accessible)
            theta, _w, _n, _c = allel2.windowed_watterson_theta(pos, ac, windows=windows, is_accessible=accessible)
            d, _w, _c = allel2.windowed_tajima_d(pos, ac, windows=windows, min_sites=3)
        for i, (a, b) in enumerate(windows):
            vals = [pi[i], theta[i], d[i]]
            fh.write("\t".join([chrom, str(a), str(b), str(int(n_bases[i])), str(int(counts[i])),
                                *("" if np.isnan(v) else format(float(v), ".10g") for v in vals)]) + "\n")


def gather(parts: list[Path], out: Path) -> None:
    lines = []
    for i, p in enumerate(parts):
        text = p.read_text().splitlines()
        lines += text if i == 0 else text[1:]
    out.write_text("\n".join(lines) + "\n")


def plot(cfg: dict, tables: list[Path], groups: list[str], colors_tsv: Path, figdir: Path) -> None:
    from .figures import new_figure, read_colors, save_figure, set_title

    colors = read_colors(colors_tsv)
    data = {}
    for g, t in zip(groups, tables):
        with open(t, newline="") as fh:
            data[g] = list(csv.DictReader(fh, delimiter="\t"))
    labels = {"pi": "Nucleotide diversity (pi)", "theta": "Watterson theta", "tajima_d": "Tajima's D"}
    for stat in STATS:
        values = [[float(r[stat]) for r in data[g] if r[stat] != ""] for g in groups]
        fig, ax = new_figure("single", height_mm=60)
        present = [i for i, v in enumerate(values) if v]
        if present:
            bp = ax.boxplot([values[i] for i in present], positions=[i + 1 for i in present],
                            patch_artist=True, widths=0.6, flierprops={"markersize": 2})
            for patch, i in zip(bp["boxes"], present):
                patch.set_facecolor(colors[groups[i]]["color"])
                patch.set_linewidth(0.6)
            for med in bp["medians"]:
                med.set_color("#000000")
        ax.set_xticks(range(1, len(groups) + 1))
        ax.set_xticklabels([colors[g]["label"] for g in groups])
        ax.set_ylabel(labels[stat])
        set_title(ax, labels[stat], cfg)
        rows = [(g, r["chrom"], r["start"], r["end"], r[stat]) for g in groups for r in data[g]]
        save_figure(fig, figdir, f"pi_theta_tajima_{stat}",
                    {"group": [x[0] for x in rows], "chrom": [x[1] for x in rows], "start": [x[2] for x in rows],
                     "end": [x[3] for x in rows], stat: [x[4] for x in rows]}, cfg)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("compute")
    c.add_argument("--config-json", required=True)
    c.add_argument("--chrom", required=True)
    c.add_argument("--bcf", required=True, type=Path)
    c.add_argument("--mask", type=Path)
    c.add_argument("--out", required=True, type=Path)
    g = sub.add_parser("gather")
    g.add_argument("--parts", nargs="+", required=True, type=Path)
    g.add_argument("--out", required=True, type=Path)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--tables", nargs="+", required=True, type=Path)
    p.add_argument("--groups", nargs="+", required=True)
    p.add_argument("--colors", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "compute":
        compute(json.loads(a.config_json), a.chrom, a.bcf, a.mask, a.out)
    elif a.cmd == "gather":
        gather(a.parts, a.out)
    else:
        plot(json.loads(a.config_json), a.tables, a.groups, a.colors, a.figdir)
    return 0
