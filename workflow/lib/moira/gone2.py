"""GONE2 (external binary): Ne trajectory per population group from the
spectrum of linkage disequilibrium, in independent-runs mode.

Steps per group: one plain VCF of the group's biallelic SNPs (group stage, on
the group's callable mask unless use_mask is false; selected chromosomes or a
region set; chromosomes spanning less than 20 cM at the species recombination
rate left out, since GONE2 refuses them) -> one job per run with its own seed
derived from the global seed, the group and the run number (each run keeps
GONE2's _GONE2_Ne, _GONE2_d2 and _GONE2_STATS) -> gather: replicate matrix and
per-generation mean with a 95% t-interval, on GONE2's own generation labels,
with years when species.generation_time is set -> figures. Then the robustness
statistic G per generation (see `run_g`), its table and one figure per group.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import subprocess
import sys
from pathlib import Path

from . import params
from .seeds import derive_seed, global_seed
from .stages import _q, _sh, regions_option
from .tables import read_tsv, write_tsv

DEFAULTS = {"genotype_type": 0, "snps": 1_000_000, "maf": None, "structure": False, "threads": 4,
            "runs": 30, "min_success_fraction": 0.9, "retries": 5, "g_thresholds": [10, 100]}
GENOTYPE_TYPES = {0: "unphased diploids", 1: "haploids", 2: "phased diploids", 3: "low-coverage"}
MIN_CHROMOSOME_CM = 20.0  # GONE2 stops on any chromosome spanning less
MAX_LOCI = 2_000_000  # GONE2's default build (MAXLOCI) reads at most this many loci

ANALYSIS = params.Analysis("gone2", DEFAULTS)


def validate(cfg: dict) -> None:
    s = ANALYSIS.settings(cfg)
    found = ANALYSIS.problems(cfg, positive=("snps", "threads", "runs"), non_negative=("retries",),
                              fractions={"min_success_fraction": (0, 1, True)})
    if isinstance(s["genotype_type"], bool) or s["genotype_type"] not in GENOTYPE_TYPES:
        found.append(f"params.gone2.genotype_type must be one of {sorted(GENOTYPE_TYPES)} "
                     f"({', '.join(f'{k}: {v}' for k, v in GENOTYPE_TYPES.items())})")
    maf = s["maf"]
    if maf is not None and not (isinstance(maf, (int, float)) and not isinstance(maf, bool) and 0 < maf < 0.5):
        found.append(f"params.gone2.maf must be empty or between 0 and 0.5, not {maf!r}")
    th = s["g_thresholds"]
    if not (isinstance(th, list) and len(th) == 2
            and all(isinstance(x, (int, float)) and not isinstance(x, bool) and x > 0 for x in th) and th[0] < th[1]):
        found.append(f"params.gone2.g_thresholds must be two increasing positive numbers, not {th!r}")
    if not isinstance(s["structure"], bool):
        found.append(f"params.gone2.structure must be true or false, not {s['structure']!r}")
    params.raise_if(found)


def cm_per_mb(cfg: dict) -> float:
    """species.recombination_rate (per base per generation) in cM per Mb, as GONE2's -r."""
    return float(cfg["species"]["recombination_rate"]) * 1e8


def run_seed(cfg: dict, group: str, run: int) -> int:
    return derive_seed(global_seed(cfg), "gone2", group, run)


# ---- run layout (one directory per group and run) ---------------------------------------------
OUTPUTS = ("Ne", "d2", "STATS")


def run_numbers(cfg: dict) -> list[int]:
    return list(range(1, ANALYSIS.settings(cfg)["runs"] + 1))


def run_dir(rundir: Path, group: str, run: int) -> Path:
    return Path(rundir) / group / f"r{run}"


def output_file(cfg: dict, outdir: Path, kind: str) -> Path:
    """A GONE2 output of the run in `outdir` (kind: Ne, d2 or STATS); with the
    structure option GONE2 names them _GONE2_mix_<kind>."""
    middle = "_GONE2_mix_" if ANALYSIS.settings(cfg)["structure"] else "_GONE2_"
    return Path(outdir) / f"run{middle}{kind}"


def read_ne(path: Path) -> dict[int, float]:
    """Generation -> Ne. The second column is Ne_diploids, Ne_haploids (haploid data)
    or N_T (structure option) depending on the run, so it is read by position."""
    rows = read_tsv(path)
    if not rows:
        return {}
    column = list(rows[0])[1]
    return {int(r["Generation"]): float(r[column]) for r in rows}


def t_interval(values: list[float], level: float = 0.95) -> tuple[float, float, float]:
    """(mean, low, high): Student t-interval of the mean; low and high are NaN for one value."""
    n = len(values)
    mean = sum(values) / n
    if n < 2:
        return mean, math.nan, math.nan
    from scipy import stats  # not in Snakemake's own environment, which imports this module
    sd = math.sqrt(sum((v - mean) ** 2 for v in values) / (n - 1))
    half = float(stats.t.ppf(0.5 + level / 2, n - 1)) * sd / math.sqrt(n)
    return mean, mean - half, mean + half


# ---- input ------------------------------------------------------------------------------------
def prepare(cfg: dict, group: str, bcfs: list[Path], out_vcf: Path, chroms_tsv: Path) -> None:
    """The group's plain VCF (GT only) for GONE2, without chromosomes under 20 cM."""
    out_vcf.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_vcf.with_suffix(".all.bcf")
    regions = regions_option(ANALYSIS.regions(cfg), out_vcf.with_suffix(".regions.tsv"))
    _sh(f"bcftools concat --no-version -a {regions}-Ou {' '.join(_q(b) for b in bcfs)} "
        f"| bcftools annotate --no-version -x INFO,^FORMAT/GT -Ob -o {_q(tmp)} && bcftools index -f {_q(tmp)}")
    spans = _spans(tmp)
    rate = cm_per_mb(cfg)
    rows = [{"chrom": c, "snps": n, "span_bp": hi - lo, "span_cm": (hi - lo) / 1e6 * rate,
             "kept": (hi - lo) / 1e6 * rate >= MIN_CHROMOSOME_CM} for c, (n, lo, hi) in spans.items()]
    write_tsv(chroms_tsv, ["chrom", "snps", "span_bp", "span_cm", "kept"], rows)
    dropped = [r["chrom"] for r in rows if not r["kept"]]
    kept = [r["chrom"] for r in rows if r["kept"]]
    if dropped:
        print(f"WARNING: gone2: {group}: chromosomes spanning less than {MIN_CHROMOSOME_CM:g} cM at "
              f"{rate:g} cM/Mb left out (GONE2 refuses them): {', '.join(dropped)}", file=sys.stderr)
    if not kept:
        tmp.unlink(missing_ok=True)
        raise SystemExit(f"gone2: {group}: no chromosome spans at least {MIN_CHROMOSOME_CM:g} cM at "
                         f"{rate:g} cM/Mb (species.recombination_rate); see {chroms_tsv}")
    n_loci = sum(r["snps"] for r in rows if r["kept"])
    if n_loci > MAX_LOCI:
        print(f"WARNING: gone2: {group}: {n_loci} SNPs, more than the {MAX_LOCI} loci GONE2's default build "
              "reads (rebuild it with a larger MAXLOCI)", file=sys.stderr)
    _sh(f"bcftools view --no-version -r {_q(','.join(kept))} -Ov -o {_q(out_vcf)} {_q(tmp)}")
    tmp.unlink()
    Path(str(tmp) + ".csi").unlink(missing_ok=True)


def _spans(bcf: Path) -> dict[str, tuple[int, int, int]]:
    """chrom -> (SNP count, first position, last position)."""
    out: dict[str, tuple[int, int, int]] = {}
    proc = subprocess.run(["bcftools", "query", "-f", "%CHROM\t%POS\n", str(bcf)],
                          capture_output=True, text=True, check=True)
    for line in proc.stdout.splitlines():
        c, p = line.split("\t")
        n, lo, hi = out.get(c, (0, int(p), int(p)))
        out[c] = (n + 1, min(lo, int(p)), max(hi, int(p)))
    return out


# ---- one run ----------------------------------------------------------------------------------
def command(cfg: dict, binary: Path, vcf: Path, prefix: Path, seed: int, threads: int) -> list[str]:
    s = ANALYSIS.settings(cfg)
    cmd = [str(binary), "-g", str(s["genotype_type"]), "-s", str(s["snps"]), "-t", str(threads),
           "-r", f"{cm_per_mb(cfg):.10g}", "-S", str(seed), "-o", str(prefix)]
    if s["maf"] is not None:
        cmd += ["-M", str(s["maf"])]
    if s["structure"]:
        cmd.append("-x")
    return [*cmd, str(vcf)]


def run(cfg: dict, binary: Path, vcf: Path, group: str, run_no: int, threads: int, outdir: Path,
        last_attempt: bool) -> int:
    """One seeded GONE2 run; a run that fails on its last attempt is recorded as failed."""
    outdir.mkdir(parents=True, exist_ok=True)
    seed = run_seed(cfg, group, run_no)
    proc = subprocess.run(command(cfg, binary, vcf.resolve(), outdir / "run", seed, threads),
                          cwd=outdir, capture_output=True, text=True, check=False)
    (outdir / "gone2.log").write_text(proc.stdout + proc.stderr)
    # the run is kept with all three files (the robustness statistic reads d2 and STATS)
    files = [output_file(cfg, outdir, kind) for kind in OUTPUTS]
    ok = proc.returncode == 0 and all(f.exists() for f in files) and bool(read_ne(files[0]))
    if not ok and not last_attempt:  # let Snakemake retry (with more memory)
        print(proc.stdout + proc.stderr, file=sys.stderr)
        return 1
    status = {"group": group, "run": run_no, "seed": seed, "status": "ok" if ok else "failed"}
    (outdir / "status.json").write_text(json.dumps(status, indent=1) + "\n")
    return 0


# ---- gather -----------------------------------------------------------------------------------
def gather(cfg: dict, group: str, rundir: Path, out_replicates: Path, out_summary: Path) -> None:
    s = ANALYSIS.settings(cfg)
    runs = run_numbers(cfg)
    status = {i: json.loads((run_dir(rundir, group, i) / "status.json").read_text())["status"] for i in runs}
    ok = [i for i in runs if status[i] == "ok"]
    if len(ok) < s["min_success_fraction"] * len(runs):
        raise SystemExit(f"gone2: {group}: only {len(ok)} of {len(runs)} runs succeeded, fewer than "
                         f"params.gone2.min_success_fraction ({s['min_success_fraction']}); see the run logs "
                         f"in {rundir}")
    ne = {i: read_ne(output_file(cfg, run_dir(rundir, group, i), "Ne")) for i in ok}
    generations = sorted(set().union(*(set(v) for v in ne.values())))
    write_tsv(out_replicates, ["generation", *(f"r{i}" for i in ok)],
              [{"generation": g, **{f"r{i}": ne[i].get(g) for i in ok}} for g in generations])
    gen_time = cfg["species"].get("generation_time")
    rows = []
    for g in generations:
        values = [ne[i][g] for i in ok if g in ne[i]]
        mean, low, high = t_interval(values)
        rows.append({"generation": g, "years": g * gen_time if gen_time else None, "n_runs": len(values),
                     "ne_mean": mean, "ne_ci_low": low, "ne_ci_high": high})
    write_tsv(out_summary, ["generation", "years", "n_runs", "ne_mean", "ne_ci_low", "ne_ci_high"], rows)


# ---- robustness statistic -----------------------------------------------------------------------
N_EFFECTIVE = re.compile(r"# Effective Number of individuals for correlations.*?:\n\s*([^\n#]+)")


def n_effective(stats_path: Path) -> float:
    """n: "Effective Number of individuals for correlations (corrected for missing
    genotypes)" from a run's _GONE2_STATS file."""
    m = N_EFFECTIVE.search(Path(stats_path).read_text())
    if m is None:
        raise ValueError(f"effective number of individuals not found in {stats_path}")
    return float(m.group(1))


def run_g(cfg: dict, outdir: Path) -> list[dict]:
    """G = n·sqrt(theta)/Ne per generation for one run (Santiago et al. 2020,
    supplementary section 11). theta is the number of SNP pairs of a recombination
    bin c, mapped to generation round(1/(2c)) and summed over bins mapped to the same
    generation; only generations GONE2 estimated Ne for are kept (a sparse curve).
    The mapping is an approximation for the diagnostic only (divergences register:
    gone2-g-generation-mapping)."""
    n = n_effective(output_file(cfg, outdir, "STATS"))
    ne = read_ne(output_file(cfg, outdir, "Ne"))
    theta: dict[int, int] = {}
    for r in read_tsv(output_file(cfg, outdir, "d2")):
        g = round(1 / (2 * float(r["c_bin"])))
        theta[g] = theta.get(g, 0) + int(r["number_of_SNP_pairs"])
    return [{"generation": g, "theta": t, "n": n, "ne": ne[g], "g": n * math.sqrt(t) / ne[g]}
            for g, t in sorted(theta.items()) if g in ne]


def reliability(g: float, thresholds: list[float]) -> str:
    """low below the first threshold, minimal between the two, good from the second."""
    return "low" if g < thresholds[0] else ("minimal" if g < thresholds[1] else "good")


def robustness(cfg: dict, groups: list[str], rundir: Path, out: Path) -> None:
    """G on the successful independent runs of every group: per generation the mean
    and 95% t-interval over runs (like Ne), with the means of n, theta and Ne."""
    s = ANALYSIS.settings(cfg)
    gen_time = cfg["species"].get("generation_time")
    rows = []
    for group in groups:
        per_gen: dict[int, list[dict]] = {}
        for i in run_numbers(cfg):
            outdir = run_dir(rundir, group, i)
            if json.loads((outdir / "status.json").read_text())["status"] != "ok":
                continue
            for r in run_g(cfg, outdir):
                per_gen.setdefault(r["generation"], []).append(r)
        for g, rs in sorted(per_gen.items()):
            mean, low, high = t_interval([r["g"] for r in rs])
            rows.append({"group": group, "generation": g, "years": g * gen_time if gen_time else None,
                         "n_runs": len(rs), **{k: sum(r[k] for r in rs) / len(rs) for k in ("n", "theta", "ne")},
                         "g_mean": mean, "g_ci_low": low, "g_ci_high": high,
                         "reliability": reliability(mean, s["g_thresholds"])})
    write_tsv(out, ["group", "generation", "years", "n_runs", "n", "theta", "ne", "g_mean", "g_ci_low", "g_ci_high",
                    "reliability"], rows)


# ---- CLI ----------------------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--group", required=True)
    p.add_argument("--bcfs", nargs="+", required=True, type=Path)
    p.add_argument("--vcf", required=True, type=Path)
    p.add_argument("--chromosomes", required=True, type=Path)
    r = sub.add_parser("run")
    r.add_argument("--binary", required=True, type=Path)
    r.add_argument("--vcf", required=True, type=Path)
    r.add_argument("--group", required=True)
    r.add_argument("--run", required=True, type=int)
    r.add_argument("--threads", type=int, default=1)
    r.add_argument("--outdir", required=True, type=Path)
    r.add_argument("--attempt", type=int, default=1)
    r.add_argument("--max-attempts", type=int, default=1)
    g = sub.add_parser("gather")
    g.add_argument("--group", required=True)
    g.add_argument("--rundir", required=True, type=Path)
    g.add_argument("--replicates", required=True, type=Path)
    g.add_argument("--summary", required=True, type=Path)
    rb = sub.add_parser("robustness")
    rb.add_argument("--groups", nargs="+", required=True)
    rb.add_argument("--rundir", required=True, type=Path)
    rb.add_argument("--out", required=True, type=Path)
    rp = sub.add_parser("plot-robustness")
    rp.add_argument("--table", required=True, type=Path)
    rp.add_argument("--summaries", nargs="+", required=True, type=Path)
    rp.add_argument("--groups", nargs="+", required=True)
    rp.add_argument("--colors", required=True, type=Path)
    rp.add_argument("--figdir", required=True, type=Path)
    f = sub.add_parser("plot")
    f.add_argument("--summaries", nargs="+", required=True, type=Path)
    f.add_argument("--groups", nargs="+", required=True)
    f.add_argument("--colors", required=True, type=Path)
    f.add_argument("--figdir", required=True, type=Path)
    for x in (p, r, g, rb, rp, f):
        x.add_argument("--config-json", required=True)
    a = ap.parse_args(argv)
    cfg = json.loads(a.config_json)
    if a.cmd == "prepare":
        prepare(cfg, a.group, a.bcfs, a.vcf, a.chromosomes)
    elif a.cmd == "run":
        return run(cfg, a.binary, a.vcf, a.group, a.run, a.threads, a.outdir, a.attempt >= a.max_attempts)
    elif a.cmd == "gather":
        gather(cfg, a.group, a.rundir, a.replicates, a.summary)
    elif a.cmd == "robustness":
        robustness(cfg, a.groups, a.rundir, a.out)
    elif a.cmd == "plot-robustness":
        from .plots.gone2 import plot_robustness
        plot_robustness(cfg, a.table, dict(zip(a.groups, a.summaries)), a.colors, a.figdir)
    else:
        from .plots.gone2 import plot
        plot(cfg, dict(zip(a.groups, a.summaries)), a.colors, a.figdir)
    return 0
