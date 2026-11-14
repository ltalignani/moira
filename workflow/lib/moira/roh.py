"""Runs of homozygosity (scikit-allel2 multinomial HMM) and weighted FROH.

One job per sample, on its group's multiallelic stage and callable mask. Per
chromosome, the HMM sees hets/homs at the sample's called variant sites; the
callable mask, minus the sample's missing genotypes, is the accessibility (a
missing genotype is not read as homozygous: register roh-missing-genotypes).
ROH shorter than `min_roh` are dropped. With a region set (overlapping regions
merged), only the regions are analysed and ROH are cut to them.
FROH = callable bases inside ROH / callable bases of the analysed regions,
summed over chromosomes (register: weighted-froh). Non-marginal ROH are also
counted apart, like the legacy count of ROH above 100 kb.
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

from . import params
from .inputcheck import _read_fai
from .mask import load_bool_array, read_samples
from .seeds import derive_seed, global_seed

DEFAULTS = {"phet_roh": 0.0015, "phet_nonroh": [0.0025, 0.01, 0.0015], "transition": 1e-6,
            "min_roh": 100_000}


def settings(cfg: dict) -> dict:
    return params.settings(cfg, "roh", DEFAULTS)


def selected_chromosomes(cfg: dict) -> list[str]:
    return params.selected_chromosomes(cfg, settings(cfg))


def validate(cfg: dict) -> None:
    s = settings(cfg)
    found = params.problems(cfg, "roh", s, non_negative=("min_roh",),
                            fractions={"phet_roh": (0, 1, False), "transition": (0, 1, False)})
    nonroh = s["phet_nonroh"]
    if (not isinstance(nonroh, list) or not nonroh
            or not all(isinstance(x, (int, float)) and not isinstance(x, bool) and 0 < x < 1 for x in nonroh)):
        found.append(f"params.roh.phet_nonroh: must be a list of probabilities in (0, 1) (got {nonroh!r})")
    params.raise_if(found)


def sample_genotypes(bcf: Path, code: str) -> tuple[np.ndarray, np.ndarray]:
    """Positions and (n_sites, 2) genotype calls of one sample (-1 = missing)."""
    pos, gv = [], []
    with subprocess.Popen(["bcftools", "query", "-s", code, "-f", "%POS[\t%GT]\n", str(bcf)],
                          stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            p, gt = line.rstrip("\n").split("\t")
            alleles = gt.replace("|", "/").split("/")
            if len(alleles) != 2:
                continue
            pos.append(int(p))
            gv.append([-1 if a == "." else int(a) for a in alleles])
    if proc.returncode != 0:
        raise RuntimeError(f"bcftools query failed on {bcf}")
    return np.asarray(pos, dtype="i8"), np.asarray(gv, dtype="i1").reshape(-1, 2)


def region_intervals(cfg: dict, chrom: str) -> list[tuple[int, int]] | None:
    """Regions of the region set on `chrom`, overlapping or touching ones merged
    (1-based, inclusive); None without a region set."""
    rs = settings(cfg).get("region_set")
    if not rs:
        return None
    merged: list[list[int]] = []
    for lo, hi in sorted((r["start"], r["end"]) for r in cfg["regions"][rs] if r["chrom"] == chrom):
        if merged and lo <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    return [(lo, hi) for lo, hi in merged]


def sample_accessible(accessible: np.ndarray, pos: np.ndarray, gv: np.ndarray) -> np.ndarray:
    """The callable mask with the sample's missing genotypes made inaccessible
    (the HMM would otherwise read them as homozygous)."""
    out = accessible.copy()
    missing = (gv < 0).any(axis=1)
    out[pos[missing] - 1] = False
    return out


SEGMENT_COLS = ["code", "chrom", "start", "stop", "length", "callable_length", "is_marginal"]
FROH_COLS = ["code", "n_roh", "roh_length", "roh_callable_length", "callable_length", "froh",
             "n_roh_nonmarginal", "roh_nonmarginal_length"]


def run_sample(cfg: dict, code: str, chroms: list[str], bcfs: list[Path], masks: list[Path | None],
               out_roh: Path, out_froh: Path) -> None:
    import allel2

    s = settings(cfg)
    lengths = _read_fai(Path(cfg["input"]["reference"]))
    segments, callable_total = [], 0
    for chrom, bcf, mask in zip(chroms, bcfs, masks):
        length = lengths[chrom]
        accessible = load_bool_array(mask, length, chrom) if mask else np.ones(length, dtype=bool)
        bounds = region_intervals(cfg, chrom)
        if bounds is not None:
            inside = np.zeros(length, dtype=bool)
            for lo, hi in bounds:
                inside[lo - 1:hi] = True
            accessible &= inside
        pos, gv = sample_genotypes(bcf, code)
        if len(pos):
            keep = accessible[pos - 1]
            pos, gv = pos[keep], gv[keep]
        accessible = sample_accessible(accessible, pos, gv)
        callable_total += int(accessible.sum())
        called = (gv >= 0).all(axis=1)
        pos, gv = pos[called], gv[called]
        if len(pos) == 0:
            continue
        df, _contig_froh = allel2.roh_mhmm(allel2.GenotypeVector(gv), pos, phet_roh=s["phet_roh"],
                                           phet_nonroh=tuple(s["phet_nonroh"]), transition=s["transition"],
                                           min_roh=s["min_roh"], is_accessible=accessible, contig_size=length)
        for r in df.itertuples():
            # with a region set, ROH are cut to the analysed regions (the HMM spans the whole contig)
            pieces = ([(int(r.start), int(r.stop))] if bounds is None
                      else [(max(int(r.start), lo), min(int(r.stop), hi)) for lo, hi in bounds])
            for a, b in pieces:
                if b - a + 1 >= s["min_roh"]:
                    segments.append({"code": code, "chrom": chrom, "start": a, "stop": b, "length": b - a + 1,
                                     "callable_length": int(accessible[a - 1:b].sum()),
                                     "is_marginal": bool(r.is_marginal)})
    out_roh.parent.mkdir(parents=True, exist_ok=True)
    with open(out_roh, "w") as fh:
        fh.write("\t".join(SEGMENT_COLS) + "\n")
        for seg in segments:
            fh.write("\t".join(str(seg[c]) for c in SEGMENT_COLS) + "\n")
    roh_callable = sum(x["callable_length"] for x in segments)
    if not callable_total:
        print(f"WARNING: roh: {code} has no callable base in the analysed regions", file=sys.stderr)
    nonmarginal = [x for x in segments if not x["is_marginal"]]
    row = {"code": code, "n_roh": len(segments), "roh_length": sum(x["length"] for x in segments),
           "roh_callable_length": roh_callable, "callable_length": callable_total,
           "froh": format(roh_callable / callable_total, ".10g") if callable_total else "nan",
           "n_roh_nonmarginal": len(nonmarginal), "roh_nonmarginal_length": sum(x["length"] for x in nonmarginal)}
    out_froh.write_text("\t".join(FROH_COLS) + "\n" + "\t".join(str(row[c]) for c in FROH_COLS) + "\n")


def gather(roh_parts: list[Path], froh_parts: list[Path], samples_tsv: Path, outdir: Path) -> None:
    group_of = {c: g for _v, c, g in read_samples(samples_tsv)}
    outdir.mkdir(parents=True, exist_ok=True)
    with open(outdir / "roh_segments.tsv", "w") as fh:
        fh.write("\t".join(SEGMENT_COLS) + "\n")
        for p in roh_parts:
            for line in p.read_text().splitlines()[1:]:
                fh.write(line + "\n")
    cols = ["code", "group", *FROH_COLS[1:]]
    with open(outdir / "froh.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for p in froh_parts:
            with open(p, newline="") as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    fh.write("\t".join(group_of[r["code"]] if c == "group" else r[c] for c in cols) + "\n")


def plot(cfg: dict, outdir: Path, colors_tsv: Path, figdir: Path) -> None:
    from .figures import new_figure, read_colors, save_figure, set_title

    with open(outdir / "froh.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    colors = read_colors(colors_tsv)
    groups = sorted({r["group"] for r in rows})
    fig, ax = new_figure("single", height_mm=60)
    rng = np.random.default_rng(derive_seed(global_seed(cfg), "roh-figure-jitter"))  # legibility only
    for i, g in enumerate(groups):
        vals = [float(r["froh"]) for r in rows if r["group"] == g and r["froh"] != "nan"]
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


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("sample")
    s.add_argument("--config-json", required=True)
    s.add_argument("--code", required=True)
    s.add_argument("--chroms", nargs="+", required=True)
    s.add_argument("--bcfs", nargs="+", required=True, type=Path)
    s.add_argument("--masks", nargs="*", default=[], type=Path)
    s.add_argument("--out-roh", required=True, type=Path)
    s.add_argument("--out-froh", required=True, type=Path)
    g = sub.add_parser("gather")
    g.add_argument("--roh", nargs="+", required=True, type=Path)
    g.add_argument("--froh", nargs="+", required=True, type=Path)
    g.add_argument("--samples", required=True, type=Path)
    g.add_argument("--outdir", required=True, type=Path)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--colors", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "sample":
        masks = a.masks if a.masks else [None] * len(a.chroms)
        run_sample(json.loads(a.config_json), a.code, a.chroms, a.bcfs, masks, a.out_roh, a.out_froh)
    elif a.cmd == "gather":
        gather(a.roh, a.froh, a.samples, a.outdir)
    else:
        plot(json.loads(a.config_json), a.outdir, a.colors, a.figdir)
    return 0
