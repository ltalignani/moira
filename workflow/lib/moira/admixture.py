"""ADMIXTURE (external binary) over a K range, random SNP subsets and replicates.

Steps: one genome-wide plink set from the admixture filter-profile stage
(selected chromosomes or a region set) -> random SNP subsets F1..Fn -> one job
per (subset, K, replicate) with its own seed and output (interrupted runs
resume) -> gather (cross-validation table, best Q matrix per K, minimum share
of successful runs) -> figures. Every seed derives from the global seed.
The best replicate of a K is its run with the lowest cross-validation error.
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

from .config import ConfigError
from .seeds import derive_seed, global_seed

DEFAULTS = {"profile": "admixture", "subsets": 10, "subset_size": 100_000, "replicates": 10,
            "k_min": 1, "k_max": 5, "min_success_fraction": 0.9, "retries": 5}


def settings(cfg: dict) -> dict:
    return {**DEFAULTS, **((cfg.get("params") or {}).get("admixture") or {})}


def selected_chromosomes(cfg: dict) -> list[str]:
    chroms = cfg["genome"]["chromosomes"]
    return settings(cfg).get("chromosomes") or [c for c, v in chroms.items() if v["type"] == "autosome"]


def validate(cfg: dict) -> None:
    s, problems = settings(cfg), []
    for key in ("subsets", "subset_size", "replicates", "k_min", "k_max"):
        if not isinstance(s[key], int) or isinstance(s[key], bool) or s[key] < 1:
            problems.append(f"params.admixture.{key}: must be a positive integer (got {s[key]!r})")
    if not isinstance(s["retries"], int) or isinstance(s["retries"], bool) or s["retries"] < 0:
        problems.append(f"params.admixture.retries: must be an integer >= 0 (got {s['retries']!r})")
    if not problems and s["k_min"] > s["k_max"]:
        problems.append(f"params.admixture: k_min ({s['k_min']}) is larger than k_max ({s['k_max']})")
    f = s["min_success_fraction"]
    if not isinstance(f, (int, float)) or isinstance(f, bool) or not 0 < f <= 1:
        problems.append(f"params.admixture.min_success_fraction: must be in (0, 1] (got {f!r})")
    for c in s.get("chromosomes") or []:
        if c not in cfg["genome"]["chromosomes"]:
            problems.append(f"params.admixture.chromosomes: '{c}' is not in genome.chromosomes")
    rs = s.get("region_set")
    if rs and rs not in (cfg.get("regions") or {}):
        problems.append(f"params.admixture.region_set: unknown region set '{rs}'")
    if problems:
        raise ConfigError("Invalid Moira configuration:\n  - " + "\n  - ".join(problems))


def runs(cfg: dict) -> list[tuple[int, int, int]]:
    s = settings(cfg)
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
    s = settings(cfg)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    regions = ""
    if s.get("region_set"):
        bed = prefix.with_suffix(".regions.tsv")
        bed.write_text("".join(f"{r['chrom']}\t{r['start']}\t{r['end']}\n"
                               for r in cfg["regions"][s["region_set"]]))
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
    s = settings(cfg)
    ids = [l.split("\t")[1] for l in prefix.with_suffix(".bim").read_text().splitlines()]
    keep = choose_subset(len(ids), s["subset_size"], derive_seed(global_seed(cfg), "admixture-subset", subset))
    out.parent.mkdir(parents=True, exist_ok=True)
    lst = out.with_suffix(".snps.txt")
    lst.write_text("".join(ids[i] + "\n" for i in keep))
    _sh(f"plink2 --bfile {_q(prefix)} --allow-extra-chr --extract {_q(lst)} --make-bed --out {_q(out)} > /dev/null")


# ---- one run ----------------------------------------------------------------------------------
CV_RE = re.compile(r"CV error \(K=(\d+)\):\s*([0-9.eE+-]+)")
LL_RE = re.compile(r"^Loglikelihood:\s*([0-9.eE+-]+)", re.M)


def run(binary: Path, bed: Path, k: int, seed: int, threads: int, outdir: Path, last_attempt: bool) -> int:
    outdir.mkdir(parents=True, exist_ok=True)
    # same form as the ADMIXTURE manual and the legacy runs: admixture -s SEED -jN --cv FILE.bed K
    proc = subprocess.run([str(binary), "-s", str(seed), f"-j{threads}", "--cv", str(bed.resolve()), str(k)],
                          cwd=outdir, capture_output=True, text=True)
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
            for code, row in zip(codes, rows):
                fh.write("\t".join([code, *row]) + "\n")
    (outdir / "status.json").write_text(json.dumps(status, indent=1) + "\n")
    return 0


# ---- gather -----------------------------------------------------------------------------------
def gather(cfg: dict, rundir: Path, samples_tsv: Path, outdir: Path) -> None:
    s = settings(cfg)
    all_runs = runs(cfg)
    rows = []
    for f, k, r in all_runs:
        st = json.loads((rundir / f"F{f}" / f"K{k}" / f"r{r}" / "status.json").read_text())
        rows.append({"subset": f, "K": k, "replicate": r, **st})
    ok = [x for x in rows if x["status"] == "ok"]
    outdir.mkdir(parents=True, exist_ok=True)
    cols = ["subset", "K", "replicate", "seed", "cv_error", "loglikelihood", "status"]
    with open(outdir / "admixture_cv.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for x in rows:
            fh.write("\t".join("" if x[c] is None else str(x[c]) for c in cols) + "\n")
    if len(ok) < s["min_success_fraction"] * len(rows):
        raise SystemExit(f"admixture: only {len(ok)} of {len(rows)} runs succeeded, fewer than "
                         f"params.admixture.min_success_fraction ({s['min_success_fraction']}); "
                         f"see {outdir / 'admixture_cv.tsv'} and the run logs")
    group_of = {c: g for _v, c, g in (l.split("\t") for l in samples_tsv.read_text().splitlines()[1:] if l)}
    for k in range(s["k_min"], s["k_max"] + 1):
        cand = [x for x in ok if x["K"] == k]
        out = outdir / f"admixture_Q_K{k}.tsv"
        if not cand:
            print(f"WARNING: admixture: no successful run for K={k}", file=sys.stderr)
            out.write_text("code\tgroup\tsource\n")
            continue
        best = min(cand, key=lambda x: (x["cv_error"], x["subset"], x["replicate"]))
        q = rundir / f"F{best['subset']}" / f"K{k}" / f"r{best['replicate']}" / "run.Q.tsv"
        with open(q, newline="") as fh:
            qrows = list(csv.DictReader(fh, delimiter="\t"))
        clusters = [f"Q{i}" for i in range(1, k + 1)]
        with open(out, "w") as fh:
            fh.write("\t".join(["code", "group", *clusters, "source"]) + "\n")
            for r in qrows:
                fh.write("\t".join([r["code"], group_of[r["code"]], *(r[c] for c in clusters),
                                    f"F{best['subset']}_r{best['replicate']}"]) + "\n")


# ---- figures ----------------------------------------------------------------------------------
def plot(cfg: dict, outdir: Path, colors_tsv: Path, figdir: Path) -> None:
    from .figures import OKABE_ITO, new_figure, read_colors, save_figure, set_title

    s = settings(cfg)
    with open(outdir / "admixture_cv.tsv", newline="") as fh:
        cv = [r for r in csv.DictReader(fh, delimiter="\t") if r["status"] == "ok"]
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
        with open(outdir / f"admixture_Q_K{k}.tsv", newline="") as fh:
            q = list(csv.DictReader(fh, delimiter="\t"))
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
    a = ap.parse_args(argv)
    cfg = json.loads(a.config_json)
    if a.cmd == "prepare":
        prepare(cfg, a.bcfs, a.prefix)
    elif a.cmd == "subset":
        make_subset(cfg, a.prefix, a.subset, a.out)
    elif a.cmd == "run":
        seed = derive_seed(global_seed(cfg), "admixture", a.subset, a.k, a.replicate)
        return run(a.binary, a.bed, a.k, seed, a.threads, a.outdir, a.attempt >= a.max_attempts)
    elif a.cmd == "gather":
        gather(cfg, a.rundir, a.samples, a.outdir)
    else:
        plot(cfg, a.outdir, a.colors, a.figdir)
    return 0
