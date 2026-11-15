"""ADMIXTURE (external binary) over a K range, random SNP subsets and replicates.

Steps: one genome-wide plink set from the admixture filter-profile stage
(selected chromosomes or a region set) -> random SNP subsets F1..Fn -> one job
per (subset, K, replicate) with its own seed and output (interrupted runs
resume) -> gather (cross-validation table, best Q matrix per K, minimum share
of successful runs) -> figures. Every seed derives from the global seed.
The best replicate of a K is its run with the lowest cross-validation error.
Optional (params.admixture.pong): pong aligns all runs, see moira.pong.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

from . import params
from .mask import read_samples
from .seeds import derive_seed, global_seed

DEFAULTS = {"profile": "admixture", "subsets": 10, "subset_size": 100_000, "replicates": 10,
            "k_min": 1, "k_max": 5, "min_success_fraction": 0.9, "retries": 5,
            "pong": False}


ANALYSIS = params.Analysis("admixture", DEFAULTS)


# ---- run layout (one directory per subset, K and replicate) -----------------------------------
def run_dir(rundir: Path, subset, k, replicate) -> Path:
    return Path(rundir) / f"F{subset}" / f"K{k}" / f"r{replicate}"


def native_q(rundir: Path, subset, k, replicate) -> Path:
    """The Q matrix as ADMIXTURE writes it (named after the subset's plink set)."""
    return run_dir(rundir, subset, k, replicate) / f"F{subset}.{k}.Q"


def source_label(subset, replicate) -> str:
    """The `source` column of a Q table: the best replicate it comes from."""
    return f"F{subset}_r{replicate}"


def parse_source(label: str) -> tuple[str, str]:
    """(subset, replicate) of a `source` label."""
    m = re.fullmatch(r"F(\d+)_r(\d+)", label)
    if m is None:
        raise ValueError(f"not an ADMIXTURE run label: {label!r}")
    return m.group(1), m.group(2)



def validate(cfg: dict) -> None:
    s = ANALYSIS.settings(cfg)
    found = ANALYSIS.problems(cfg,
                              positive=("subsets", "subset_size", "replicates", "k_min", "k_max"),
                              non_negative=("retries",), fractions={"min_success_fraction": (0, 1, True)})
    ks_valid = all(params._is_int(s[k]) and s[k] >= 1 for k in ("k_min", "k_max"))
    if ks_valid and s["k_min"] > s["k_max"]:
        found.append(f"params.admixture: k_min ({s['k_min']}) is larger than k_max ({s['k_max']})")
    if not isinstance(s["pong"], bool):
        found.append(f"params.admixture.pong must be true or false, not {s['pong']!r}")
    params.raise_if(found)


def runs(cfg: dict) -> list[tuple[int, int, int]]:
    s = ANALYSIS.settings(cfg)
    return [(f, k, r) for f in range(1, s["subsets"] + 1) for k in range(s["k_min"], s["k_max"] + 1)
            for r in range(1, s["replicates"] + 1)]


def _sh(cmd: str) -> None:
    subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)


def _q(x) -> str:
    import shlex
    return shlex.quote(str(x))


def _set_unplaced_chromosomes(bim: Path) -> None:
    """ADMIXTURE rejects non-integer chromosome codes (chr1, 2L...) in the .bim:
    mark every SNP as unplaced (code 0). Positions and SNP ids (chrom:pos) are kept."""
    lines = bim.read_text().splitlines()
    bim.write_text("".join("0\t" + l.split("\t", 1)[1] + "\n" for l in lines))


# ---- inputs -----------------------------------------------------------------------------------
def prepare(cfg: dict, bcfs: list[Path], prefix: Path) -> None:
    """One genome-wide plink set (SNP ids chrom:pos) from the per-chromosome stages."""
    s = ANALYSIS.settings(cfg)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    regions = ""
    if ANALYSIS.regions(cfg):
        bed = prefix.with_suffix(".regions.tsv")
        bed.write_text("".join(f"{r['chrom']}\t{r['start']}\t{r['end']}\n" for r in ANALYSIS.regions(cfg)))
        regions = f"-R {_q(bed)} "
    concat = " ".join(_q(b) for b in bcfs)
    _sh(f"bcftools concat -a {regions}-Ob -o {_q(prefix)}.tmp.bcf {concat} && "
        f"plink2 --bcf {_q(prefix)}.tmp.bcf --allow-extra-chr --set-all-var-ids '@:#' "
        f"--make-bed --out {_q(prefix)} > /dev/null && rm {_q(prefix)}.tmp.bcf")
    _set_unplaced_chromosomes(prefix.with_suffix(".bim"))
    n = len(prefix.with_suffix(".bim").read_text().splitlines())
    if n < s["subset_size"]:
        print(f"WARNING: admixture: {n} SNPs available, fewer than subset_size "
              f"({s['subset_size']}); every subset holds all of them", file=sys.stderr)


def choose_subset(n_snps: int, size: int, seed: int) -> np.ndarray:
    """Sorted indices of `size` SNPs drawn without replacement."""
    rng = np.random.default_rng(seed)
    return np.sort(rng.choice(n_snps, size=min(size, n_snps), replace=False))


def make_subset(cfg: dict, prefix: Path, subset: int, out: Path) -> None:
    s = ANALYSIS.settings(cfg)
    ids = [l.split("\t")[1] for l in prefix.with_suffix(".bim").read_text().splitlines()]
    keep = choose_subset(len(ids), s["subset_size"], derive_seed(global_seed(cfg), "admixture-subset", subset))
    out.parent.mkdir(parents=True, exist_ok=True)
    lst = out.with_suffix(".snps.txt")
    lst.write_text("".join(ids[i] + "\n" for i in keep))
    _sh(f"plink2 --bfile {_q(prefix)} --allow-extra-chr --extract {_q(lst)} --make-bed --out {_q(out)} > /dev/null")


# ---- one run ----------------------------------------------------------------------------------
CV_RE = re.compile(r"CV error \(K=(\d+)\):\s*([0-9.eE+-]+)")
LL_RE = re.compile(r"^Loglikelihood:\s*([0-9.eE+-]+)", re.MULTILINE)


def run(binary: Path, bed: Path, k: int, seed: int, threads: int, outdir: Path, last_attempt: bool) -> int:
    outdir.mkdir(parents=True, exist_ok=True)
    # same form as the ADMIXTURE manual and the legacy runs: admixture -s SEED -jN --cv FILE.bed K
    proc = subprocess.run([str(binary), "-s", str(seed), f"-j{threads}", "--cv", str(bed.resolve()), str(k)],
                          cwd=outdir, capture_output=True, text=True, check=False)
    (outdir / "admixture.log").write_text(proc.stdout + proc.stderr)
    status = {"seed": seed, "K": k, "status": "ok", "cv_error": None, "loglikelihood": None}
    q = outdir / f"{bed.stem}.{k}.Q"
    output = proc.stdout + "\n" + proc.stderr
    cv, ll = CV_RE.search(output), LL_RE.findall(output)
    if proc.returncode != 0 or not q.exists() or cv is None:
        if not last_attempt:  # let Snakemake retry (with more memory)
            print(proc.stdout + proc.stderr, file=sys.stderr)
            return 1
        status["status"] = "failed"
    else:
        status["cv_error"], status["loglikelihood"] = float(cv.group(2)), float(ll[-1]) if ll else None
        codes = [l.split()[1] for l in bed.with_suffix(".fam").read_text().splitlines()]
        rows = [l.split() for l in q.read_text().splitlines()]
        with open(outdir / "run.Q.tsv", "w") as fh:
            fh.write("\t".join(["code", *(f"Q{i}" for i in range(1, k + 1))]) + "\n")
            fh.writelines("\t".join([code, *row]) + "\n" for code, row in zip(codes, rows))
    (outdir / "status.json").write_text(json.dumps(status, indent=1) + "\n")
    return 0


# ---- gather -----------------------------------------------------------------------------------
def gather(cfg: dict, rundir: Path, samples_tsv: Path, outdir: Path) -> None:
    s = ANALYSIS.settings(cfg)
    all_runs = runs(cfg)
    rows = []
    for f, k, r in all_runs:
        st = json.loads((run_dir(rundir, f, k, r) / "status.json").read_text())
        rows.append({"subset": f, "K": k, "replicate": r, **st})
    ok = [x for x in rows if x["status"] == "ok"]
    outdir.mkdir(parents=True, exist_ok=True)
    cols = ["subset", "K", "replicate", "seed", "cv_error", "loglikelihood", "status"]
    with open(outdir / "admixture_cv.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        fh.writelines("\t".join("" if x[c] is None else str(x[c]) for c in cols) + "\n" for x in rows)
    if len(ok) < s["min_success_fraction"] * len(rows):
        raise SystemExit(f"admixture: only {len(ok)} of {len(rows)} runs succeeded, fewer than "
                         f"params.admixture.min_success_fraction ({s['min_success_fraction']}); "
                         f"see {outdir / 'admixture_cv.tsv'} and the run logs")
    group_of = {c: g for _v, c, g in read_samples(samples_tsv)}
    for k in range(s["k_min"], s["k_max"] + 1):
        cand = [x for x in ok if x["K"] == k]
        out = outdir / f"admixture_Q_K{k}.tsv"
        if not cand:
            print(f"WARNING: admixture: no successful run for K={k}", file=sys.stderr)
            out.write_text("code\tgroup\tsource\n")
            continue
        best = min(cand, key=lambda x: (x["cv_error"], x["subset"], x["replicate"]))
        q = run_dir(rundir, best["subset"], k, best["replicate"]) / "run.Q.tsv"
        with open(q, newline="") as fh:
            qrows = list(csv.DictReader(fh, delimiter="\t"))
        clusters = [f"Q{i}" for i in range(1, k + 1)]
        with open(out, "w") as fh:
            fh.write("\t".join(["code", "group", *clusters, "source"]) + "\n")
            for r in qrows:
                fh.write("\t".join([r["code"], group_of[r["code"]], *(r[c] for c in clusters),
                                    source_label(best["subset"], best["replicate"])]) + "\n")


# ---- figures ----------------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--config-json", required=True)
    p.add_argument("--bcfs", nargs="+", required=True, type=Path)
    p.add_argument("--prefix", required=True, type=Path)
    s = sub.add_parser("subset")
    s.add_argument("--config-json", required=True)
    s.add_argument("--prefix", required=True, type=Path)
    s.add_argument("--subset", required=True, type=int)
    s.add_argument("--out", required=True, type=Path)
    r = sub.add_parser("run")
    r.add_argument("--config-json", required=True)
    r.add_argument("--binary", required=True, type=Path)
    r.add_argument("--bed", required=True, type=Path)
    r.add_argument("--subset", required=True, type=int)
    r.add_argument("--k", required=True, type=int)
    r.add_argument("--replicate", required=True, type=int)
    r.add_argument("--threads", type=int, default=1)
    r.add_argument("--outdir", required=True, type=Path)
    r.add_argument("--attempt", type=int, default=1)
    r.add_argument("--max-attempts", type=int, default=1)
    g = sub.add_parser("gather")
    g.add_argument("--config-json", required=True)
    g.add_argument("--rundir", required=True, type=Path)
    g.add_argument("--samples", required=True, type=Path)
    g.add_argument("--outdir", required=True, type=Path)
    f = sub.add_parser("plot")
    f.add_argument("--config-json", required=True)
    f.add_argument("--outdir", required=True, type=Path)
    f.add_argument("--colors", required=True, type=Path)
    f.add_argument("--figdir", required=True, type=Path)
    pp = sub.add_parser("pong-prepare")
    pp.add_argument("--cv", required=True, type=Path)
    pp.add_argument("--rundir", required=True, type=Path)
    pp.add_argument("--samples", required=True, type=Path)
    pp.add_argument("--colors", required=True, type=Path)
    pp.add_argument("--outdir", required=True, type=Path)
    pa = sub.add_parser("pong-align")
    pa.add_argument("--config-json", required=True)
    pa.add_argument("--outdir", required=True, type=Path)
    pa.add_argument("--pong-dir", required=True, type=Path)
    pa.add_argument("--out", required=True, type=Path)
    pf = sub.add_parser("pong-plot")
    pf.add_argument("--config-json", required=True)
    pf.add_argument("--outdir", required=True, type=Path)
    pf.add_argument("--alignment", required=True, type=Path)
    pf.add_argument("--colors", required=True, type=Path)
    pf.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    cfg = json.loads(a.config_json) if "config_json" in vars(a) else None
    if a.cmd == "prepare":
        prepare(cfg, a.bcfs, a.prefix)
    elif a.cmd == "subset":
        make_subset(cfg, a.prefix, a.subset, a.out)
    elif a.cmd == "run":
        seed = derive_seed(global_seed(cfg), "admixture", a.subset, a.k, a.replicate)
        return run(a.binary, a.bed, a.k, seed, a.threads, a.outdir, a.attempt >= a.max_attempts)
    elif a.cmd == "gather":
        gather(cfg, a.rundir, a.samples, a.outdir)
    elif a.cmd == "pong-prepare":
        from .pong import prepare as pong_prepare
        pong_prepare(a.cv, a.rundir, a.samples, a.colors, a.outdir)
    elif a.cmd == "pong-align":
        from .pong import alignment_table
        alignment_table(cfg, a.outdir, a.pong_dir, a.out)
    elif a.cmd == "pong-plot":
        from .plots.admixture import plot_aligned
        plot_aligned(cfg, a.outdir, a.alignment, a.colors, a.figdir)
    else:
        from .plots.admixture import plot
        plot(cfg, a.outdir, a.colors, a.figdir)
    return 0
