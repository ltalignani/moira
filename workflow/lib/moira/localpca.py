"""Local PCA (lostruct, R) on the localpca filter-profile stage.

Python prepares one genotype matrix per chromosome, R (lostruct) writes the
MDS table with the windows closest to the corners of the MDS1-MDS2 cloud
(lostruct::corners, no manual threshold), and Python gathers the tables,
merges corner windows into outlier regions and draws the figures.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np

from .config import ConfigError
from .figures import OKABE_ITO, new_figure, save_figure, set_title

DEFAULTS = {"profile": "localpca", "window_snps": 1000, "npc": 2, "nmds": 10,
            "corner_prop": 0.09, "n_corners": 3}


def settings(cfg: dict) -> dict:
    return {**DEFAULTS, **((cfg.get("params") or {}).get("localpca") or {})}


def selected_chromosomes(cfg: dict) -> list[str]:
    chroms = cfg["genome"]["chromosomes"]
    return settings(cfg).get("chromosomes") or [c for c, v in chroms.items() if v["type"] == "autosome"]


def validate(cfg: dict) -> None:
    s, problems = settings(cfg), []
    for c in s.get("chromosomes") or []:
        if c not in cfg["genome"]["chromosomes"]:
            problems.append(f"params.localpca.chromosomes: '{c}' is not in genome.chromosomes")
    for key in ("window_snps", "npc", "nmds", "n_corners"):
        if not isinstance(s[key], int) or isinstance(s[key], bool) or s[key] < 1:
            problems.append(f"params.localpca.{key}: must be a positive integer (got {s[key]!r})")
    if not isinstance(s["corner_prop"], (int, float)) or not 0 < s["corner_prop"] < 1:
        problems.append(f"params.localpca.corner_prop: must be between 0 and 1 (got {s['corner_prop']!r})")
    if problems:
        raise ConfigError("Invalid Moira configuration:\n  - " + "\n  - ".join(problems))


# ---- genotype matrix for R ----------------------------------------------------------------
def write_genotypes(zarr_path: Path, out: Path, block: int = 20000) -> None:
    """pos + one alternate-allele count column per sample (NA when missing), gzipped."""
    import zarr

    root = zarr.open(str(zarr_path), mode="r")
    pos = np.asarray(root["variants/POS"][:])
    gt_store = root["calldata/GT"]
    samples = [str(x) for x in root["samples"][:]]
    out.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(out, "wt") as fh:
        fh.write("\t".join(["pos", *samples]) + "\n")
        for lo in range(0, len(pos), block):  # by blocks of variants: memory stays bounded
            gt = np.asarray(gt_store[lo:lo + block])
            dosage = (gt > 0).sum(axis=2, dtype=np.int8).astype(str)
            dosage[(gt < 0).any(axis=2)] = "NA"
            lines = np.column_stack([pos[lo:lo + block].astype(str), dosage])
            fh.write("".join("\t".join(row) + "\n" for row in lines))


# ---- outlier regions ------------------------------------------------------------------------
def outlier_regions(rows: list[dict]) -> list[dict]:
    """Merge consecutive windows (same chromosome, consecutive window numbers)
    assigned to the same corner into one region."""
    regions: list[dict] = []
    prev = None
    for r in rows:
        corner = str(r["corner"] or "")
        if not corner:
            prev = None
            continue
        if (prev is not None and prev["chrom"] == r["chrom"] and prev["corner"] == corner
                and int(r["window"]) == prev["_last"] + 1):
            prev["end"] = int(r["end"])
            prev["n_windows"] += 1
            prev["_last"] = int(r["window"])
        else:
            prev = {"chrom": r["chrom"], "corner": corner, "start": int(r["start"]),
                    "end": int(r["end"]), "n_windows": 1, "_last": int(r["window"])}
            regions.append(prev)
    return [{k: v for k, v in reg.items() if k != "_last"} for reg in regions]


def _read(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def gather(mds_files: list[Path], out_mds: Path, out_regions: Path) -> None:
    rows = []
    for f in mds_files:
        rows += _read(f)
    if not rows:
        raise SystemExit("local PCA produced no windows (lower params.localpca.window_snps?)")
    # chromosomes with few windows have fewer MDS axes: the table carries the widest set
    n_axes = max(int(c[3:]) for r in rows for c in r if re.fullmatch(r"MDS\d+", c))
    header = ["chrom", "window", "start", "end", "n_snps", *(f"MDS{i}" for i in range(1, n_axes + 1)), "corner"]
    out_mds.parent.mkdir(parents=True, exist_ok=True)
    with open(out_mds, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in header) + "\n")
    cols = ["chrom", "corner", "start", "end", "n_windows"]
    with open(out_regions, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for reg in outlier_regions(rows):
            fh.write("\t".join(str(reg[c]) for c in cols) + "\n")


# ---- figures ----------------------------------------------------------------------------------
def _corner_colors(corners: list[str]) -> list[str]:
    return [OKABE_ITO[(int(c) - 1) % len(OKABE_ITO)] if c else "#BBBBBB" for c in corners]


FIGURES = ("along_genome_MDS1", "along_genome_MDS2", "scatter")


def _empty_figures(cfg: dict, chrom: str, figdir: Path) -> None:
    for what in FIGURES:
        fig, ax = new_figure("single", height_mm=40)
        ax.text(0.5, 0.5, f"{chrom}: too few windows for local PCA", ha="center", va="center",
                transform=ax.transAxes)
        ax.set_axis_off()
        save_figure(fig, figdir, f"localpca_{what}_{chrom}", {"window": []}, cfg)


def plot(cfg: dict, mds: Path, figdir: Path, chroms: list[str]) -> None:
    rows = _read(mds)
    for chrom in chroms:
        mine = [r for r in rows if r["chrom"] == chrom]
        if len(mine) < 2 or not all(r.get("MDS2") for r in mine):
            _empty_figures(cfg, chrom, figdir)
            continue
        mid = [(int(r["start"]) + int(r["end"])) / 2 / 1e6 for r in mine]
        corners = [r["corner"] for r in mine]
        colors = _corner_colors(corners)
        for col in ("MDS1", "MDS2"):  # one figure per axis
            fig, ax = new_figure("double", height_mm=45)
            values = [float(r[col]) for r in mine]
            ax.scatter(mid, values, c=colors, s=4, linewidths=0)
            ax.set_ylabel(col)
            ax.set_xlabel(f"{chrom} position (Mb)")
            set_title(ax, f"Local PCA {col} along {chrom}", cfg)
            save_figure(fig, figdir, f"localpca_along_genome_{col}_{chrom}",
                        {"window": [r["window"] for r in mine], "mid_mb": mid, col: values,
                         "corner": corners}, cfg)

        fig, ax = new_figure("single", height_mm=80)
        x, y = [float(r["MDS1"]) for r in mine], [float(r["MDS2"]) for r in mine]
        ax.scatter(x, y, c=colors, s=6, linewidths=0)
        for c in sorted({c for c in corners if c}):
            ax.scatter([], [], c=_corner_colors([c]), s=6, label=f"corner {c}")
        ax.set_xlabel("MDS1")
        ax.set_ylabel("MDS2")
        if any(corners):
            ax.legend(frameon=False, loc="best")
        set_title(ax, f"Local PCA MDS, {chrom}", cfg)
        save_figure(fig, figdir, f"localpca_scatter_{chrom}",
                    {"window": [r["window"] for r in mine], "MDS1": x, "MDS2": y, "corner": corners}, cfg)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("genotypes")
    g.add_argument("--zarr", required=True, type=Path)
    g.add_argument("--out", required=True, type=Path)
    t = sub.add_parser("gather")
    t.add_argument("--mds", nargs="+", required=True, type=Path)
    t.add_argument("--out-mds", required=True, type=Path)
    t.add_argument("--out-regions", required=True, type=Path)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--mds", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    p.add_argument("--chroms", nargs="+", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "genotypes":
        write_genotypes(a.zarr, a.out)
    elif a.cmd == "gather":
        gather(a.mds, a.out_mds, a.out_regions)
    else:
        plot(json.loads(a.config_json), a.mds, a.figdir, a.chroms)
    return 0
