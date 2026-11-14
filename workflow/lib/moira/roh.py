"""Runs of homozygosity (scikit-allel2 multinomial HMM) and weighted FROH.

One job per sample, on its group's multiallelic stage and callable mask. Per
chromosome, the HMM sees hets/homs at variant sites and the callable mask as
accessibility; ROH shorter than `min_roh` are dropped. With a region set, only
the regions are analysed and ROH are cut to the regions. FROH = total ROH length / callable length of the
analysed regions, summed over chromosomes (register: weighted-froh).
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


def region_bounds(cfg: dict, chrom: str) -> list[tuple[int, int]] | None:
    rs = settings(cfg).get("region_set")
    if not rs:
        return None
    return [(r["start"], r["end"]) for r in cfg["regions"][rs] if r["chrom"] == chrom]


def region_array(cfg: dict, chrom: str, length: int) -> np.ndarray | None:
    rs = settings(cfg).get("region_set")
    if not rs:
        return None
    inside = np.zeros(length, dtype=bool)
    for r in cfg["regions"][rs]:
        if r["chrom"] == chrom:
            inside[r["start"] - 1:r["end"]] = True
    return inside


def run_sample(cfg: dict, code: str, chroms: list[str], bcfs: list[Path], masks: list[Path | None],
               out_roh: Path, out_froh: Path) -> None:
    import allel2

    s = settings(cfg)
    lengths = _read_fai(Path(cfg["input"]["reference"]))
    segments, roh_total, callable_total = [], 0, 0
    for chrom, bcf, mask in zip(chroms, bcfs, masks):
        length = lengths[chrom]
        accessible = load_bool_array(mask, length, chrom) if mask else np.ones(length, dtype=bool)
        inside = region_array(cfg, chrom, length)
        if inside is not None:
            accessible &= inside
        n_callable = int(accessible.sum())
        callable_total += n_callable
        if n_callable == 0:
            continue
        pos, gv = sample_genotypes(bcf, code)
        keep = accessible[pos - 1] if len(pos) else np.zeros(0, dtype=bool)
        pos, gv = pos[keep], gv[keep]
        if len(pos) == 0:
            continue
        df, _froh = allel2.roh_mhmm(allel2.GenotypeVector(gv), pos, phet_roh=s["phet_roh"],
                                    phet_nonroh=tuple(s["phet_nonroh"]), transition=s["transition"],
                                    min_roh=s["min_roh"], is_accessible=accessible, contig_size=length)
        bounds = region_bounds(cfg, chrom)
        for r in df.itertuples():
            # with a region set, ROH are cut to the analysed regions (the HMM spans the whole contig)
            for a, b in ([(int(r.start), int(r.stop))] if bounds is None
                         else [(max(int(r.start), lo), min(int(r.stop), hi)) for lo, hi in bounds]):
                if b - a + 1 >= s["min_roh"]:
                    segments.append((chrom, a, b, b - a + 1, bool(r.is_marginal)))
                    roh_total += b - a + 1
    out_roh.parent.mkdir(parents=True, exist_ok=True)
    with open(out_roh, "w") as fh:
        fh.write("code\tchrom\tstart\tstop\tlength\tis_marginal\n")
        for seg in segments:
            fh.write(f"{code}\t" + "\t".join(str(x) for x in seg) + "\n")
    froh = roh_total / callable_total if callable_total else float("nan")
    if not callable_total:
        print(f"WARNING: roh: {code} has no callable base in the analysed regions", file=sys.stderr)
    out_froh.write_text("code\tn_roh\troh_length\tcallable_length\tfroh\n"
                        f"{code}\t{len(segments)}\t{roh_total}\t{callable_total}\t{froh:.10g}\n")


def gather(roh_parts: list[Path], froh_parts: list[Path], samples_tsv: Path, outdir: Path) -> None:
    group_of = {c: g for _v, c, g in read_samples(samples_tsv)}
    outdir.mkdir(parents=True, exist_ok=True)
    with open(outdir / "roh_segments.tsv", "w") as fh:
        fh.write("code\tchrom\tstart\tstop\tlength\tis_marginal\n")
        for p in roh_parts:
            for line in p.read_text().splitlines()[1:]:
                fh.write(line + "\n")
    with open(outdir / "froh.tsv", "w") as fh:
        fh.write("code\tgroup\tn_roh\troh_length\tcallable_length\tfroh\n")
        for p in froh_parts:
            with open(p, newline="") as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    fh.write("\t".join([r["code"], group_of[r["code"]], r["n_roh"], r["roh_length"],
                                        r["callable_length"], r["froh"]]) + "\n")


def plot(cfg: dict, outdir: Path, colors_tsv: Path, figdir: Path) -> None:
    from .figures import new_figure, read_colors, save_figure, set_title

    with open(outdir / "froh.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    colors = read_colors(colors_tsv)
    groups = sorted({r["group"] for r in rows})
    fig, ax = new_figure("single", height_mm=60)
    rng = np.random.default_rng(0)  # horizontal jitter only, for legibility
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
