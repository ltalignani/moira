"""GONE2 (external binary): Ne trajectory per population group from the
spectrum of linkage disequilibrium, with its uncertainty from a block bootstrap
(default) or from independent runs.

Steps per group: one plain VCF of the group's biallelic SNPs (group stage, on
the group's callable mask unless use_mask is false; selected chromosomes or a
region set; chromosomes spanning less than 20 cM at the species recombination
rate left out, since GONE2 refuses them) -> one job per independent run with its
own seed derived from the global seed, the group and the run number (each run
keeps GONE2's _GONE2_Ne, _GONE2_d2 and _GONE2_STATS).

- runs mode: `runs` independent runs; per generation the mean and a 95% t-interval.
- bootstrap mode: `point_runs` independent full-data runs give the point estimate
  (median); `bootstrap_replicates` replicates, each a draw with replacement of the
  group's blocks (contiguous, fixed physical size, see `block_size`) renumbered as
  distinct chromosomes and run once with its own seed, give the interval
  (percentiles 2.5 and 97.5). The draw of a replicate has its own seed derived from
  the group and replicate number, so no group depends on another. With fewer than
  20 blocks tiled on the reference Moira uses the runs mode; a group left with fewer
  than 20 blocks holding SNPs over 20 cM gets the runs-mode summary (mean and
  t-interval) of its point runs instead, with a warning.

Generations are GONE2's own labels, with years when species.generation_time is
set. Then the robustness statistic G per generation (see `run_g`) on the
independent runs, its table and one figure per group.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import statistics
import subprocess
import sys
from pathlib import Path

from . import params
from .seeds import derive_seed, global_seed
from .stages import _q, _sh, regions_option
from .tables import read_tsv, write_tsv

DEFAULTS = {"genotype_type": 0, "snps": 1_000_000, "maf": None, "structure": False, "threads": 4,
            "uncertainty": "bootstrap", "runs": 30, "bootstrap_replicates": 100, "point_runs": 10,
            "block_size": None, "min_success_fraction": 0.9, "retries": 5, "g_thresholds": [10, 100]}
UNCERTAINTY = ("bootstrap", "runs")
GENOTYPE_TYPES = {0: "unphased diploids", 1: "haploids", 2: "phased diploids", 3: "low-coverage"}
MIN_CHROMOSOME_CM = 20.0  # GONE2 stops on any chromosome spanning less
MAX_LOCI = 2_000_000  # GONE2's default build (MAXLOCI) reads at most this many loci
MAX_CHROMOSOMES = 1000  # GONE2's MAXCROMO: a bootstrap replicate has one chromosome per block
MAX_C = 0.05  # GONE2's upper bound of recombination rates between SNPs (-u)
# the largest distance GONE2 uses, in cM (Haldane): 5.27 cM; twice it is shorter than GONE2's
# 20 cM chromosome minimum, so a default block spans 21 cM (divergences register: gone2-block-size)
MAX_DISTANCE_CM = -100 * math.log(1 - 2 * MAX_C) / 2
DEFAULT_BLOCK_CM = max(2 * MAX_DISTANCE_CM, MIN_CHROMOSOME_CM + 1)
MIN_BLOCKS = 20  # fewer blocks: the bootstrap falls back to independent runs
SKIPPED = "skipped"  # status of a bootstrap replicate whose group has too few blocks
INTERVALS = {"runs": "t-interval", "bootstrap": "bootstrap percentiles"}  # summary `interval` column

ANALYSIS = params.Analysis("gone2", DEFAULTS)


def validate(cfg: dict) -> None:
    s = ANALYSIS.settings(cfg)
    found = ANALYSIS.problems(cfg, positive=("snps", "threads", "runs", "bootstrap_replicates", "point_runs"),
                              non_negative=("retries",), fractions={"min_success_fraction": (0, 1, True)})
    if s["uncertainty"] not in UNCERTAINTY:
        found.append(f"params.gone2.uncertainty must be one of {', '.join(UNCERTAINTY)}, not {s['uncertainty']!r}")
    size = s["block_size"]
    if size is not None:
        if isinstance(size, bool) or not isinstance(size, int) or size < 1:
            found.append(f"params.gone2.block_size must be empty or a positive number of bases, not {size!r}")
        elif size / 1e6 * cm_per_mb(cfg) < MIN_CHROMOSOME_CM:
            found.append(f"params.gone2.block_size: {size} bases span {size / 1e6 * cm_per_mb(cfg):.3g} cM at "
                         f"species.recombination_rate, less than the {MIN_CHROMOSOME_CM:g} cM GONE2 requires "
                         "of every chromosome (a block becomes one)")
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


def run_numbers(cfg: dict, mode: str) -> list[int]:
    """The independent runs: `runs` in the runs mode, `point_runs` in the bootstrap mode."""
    s = ANALYSIS.settings(cfg)
    return list(range(1, s["runs" if mode == "runs" else "point_runs"] + 1))


def replicate_numbers(cfg: dict) -> list[int]:
    return list(range(1, ANALYSIS.settings(cfg)["bootstrap_replicates"] + 1))


def run_dir(rundir: Path, group: str, run: int) -> Path:
    return Path(rundir) / group / f"r{run}"


def replicate_dir(rundir: Path, group: str, replicate: int) -> Path:
    return Path(rundir) / group / f"b{replicate}"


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


def percentile_interval(values: list[float]) -> tuple[float, float]:
    """Percentiles 2.5 and 97.5 (linear interpolation)."""
    import numpy as np  # not in Snakemake's own environment, which imports this module
    low, high = np.percentile(np.asarray(values, dtype=float), [2.5, 97.5])
    return float(low), float(high)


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


# ---- bootstrap blocks ---------------------------------------------------------------------------
def block_size(cfg: dict) -> int:
    """params.gone2.block_size, or by default the bases spanning DEFAULT_BLOCK_CM at
    species.recombination_rate."""
    size = ANALYSIS.settings(cfg)["block_size"]
    return size if size is not None else round(DEFAULT_BLOCK_CM / cm_per_mb(cfg) * 1e6)


def tile_blocks(intervals: list[tuple[str, int, int]], size: int) -> list[dict]:
    """Consecutive blocks of `size` bases from the start of each interval (1-based,
    inclusive); the remainder shorter than a block is left out."""
    blocks = []
    for chrom, start, end in intervals:
        for lo in range(start, end - size + 2, size):
            blocks.append({"block": len(blocks) + 1, "chrom": chrom, "start": lo, "end": lo + size - 1})
    return blocks


def plan(cfg: dict, lengths: dict[str, int]) -> tuple[str, list[dict], str | None]:
    """(mode, blocks, warning): the blocks tiled over the selected chromosomes (or the
    region set) from the reference lengths; the bootstrap falls back to the runs mode,
    with a warning, below MIN_BLOCKS blocks."""
    s = ANALYSIS.settings(cfg)
    if s["uncertainty"] == "runs":
        return "runs", [], None
    chroms = ANALYSIS.chromosomes(cfg)
    regions = ANALYSIS.regions(cfg)
    intervals = ([(r["chrom"], int(r["start"]), int(r["end"])) for r in regions if r["chrom"] in chroms]
                 if regions else [(c, 1, lengths[c]) for c in chroms])
    size = block_size(cfg)
    blocks = tile_blocks(intervals, size)
    if len(blocks) > MAX_CHROMOSOMES:
        params.raise_if([(f"params.gone2.block_size: {len(blocks)} blocks of {size} bases, more than the "
                          f"{MAX_CHROMOSOMES} chromosomes GONE2 reads; choose larger blocks")])
    if len(blocks) < MIN_BLOCKS:
        return "runs", [], (f"gone2: {len(blocks)} blocks of {size} bases, fewer than {MIN_BLOCKS}: the "
                            "uncertainty comes from independent runs instead of the block bootstrap")
    return "bootstrap", blocks, None


def index_blocks(cfg: dict, vcf: Path, blocks: list[dict], out: Path) -> None:
    """Per block: its SNPs in the group VCF (byte offset and length of their
    contiguous lines), their span in cM and whether it is kept (at least the 20 cM
    GONE2 requires of a chromosome)."""
    starts: dict[str, list[tuple[int, dict]]] = {}
    for b in blocks:
        starts.setdefault(b["chrom"], []).append((b["start"], b))
    found = {b["block"]: {"snps": 0, "offset": 0, "nbytes": 0, "first": 0, "last": 0} for b in blocks}
    offset = 0
    with open(vcf, "rb") as fh:
        for line in fh:
            here, offset = offset, offset + len(line)
            if line.startswith(b"#"):
                continue
            chrom, pos = line.split(b"\t", 2)[:2]
            pos = int(pos)
            b = _block_of(starts.get(chrom.decode(), []), pos)
            if b is None:
                continue
            f = found[b["block"]]
            if f["snps"] == 0:
                f.update(offset=here, first=pos)
            f["snps"] += 1
            f["last"] = pos
            f["nbytes"] = offset - f["offset"]
    rate = cm_per_mb(cfg)
    rows = []
    for b in blocks:
        f = found[b["block"]]
        span = (f["last"] - f["first"]) / 1e6 * rate
        rows.append({**b, "snps": f["snps"], "span_cm": span, "kept": f["snps"] > 0 and span >= MIN_CHROMOSOME_CM,
                     "offset": f["offset"], "nbytes": f["nbytes"]})
    write_tsv(out, ["block", "chrom", "start", "end", "snps", "span_cm", "kept", "offset", "nbytes"], rows)


def _block_of(starts: list[tuple[int, dict]], pos: int) -> dict | None:
    import bisect
    i = bisect.bisect_right(starts, pos, key=lambda x: x[0]) - 1
    if i < 0 or pos > starts[i][1]["end"]:
        return None
    return starts[i][1]


def draw(n: int, seed: int) -> list[int]:
    """n indices among n, with replacement."""
    import numpy as np
    return np.random.default_rng(seed).integers(0, n, size=n).tolist()


def write_replicate(vcf: Path, kept: list[dict], drawn: list[int], out: Path) -> int:
    """The replicate VCF: the drawn blocks (indices into `kept`, rows of the block
    index) in draw order, block k renamed chromosome k with positions from 1 at the
    block start; the source's contig lines are left out. Returns its SNP count."""
    n_loci = 0
    with open(vcf, "rb") as src, open(out, "wb") as dst:
        for line in src:
            if not line.startswith(b"##contig"):
                dst.write(line)
            if line.startswith(b"#CHROM"):
                break
        for k, i in enumerate(drawn, start=1):
            b = kept[i]
            src.seek(int(b["offset"]))
            start, name = int(b["start"]), str(k).encode()
            for line in src.read(int(b["nbytes"])).splitlines(True):
                _chrom, pos, rest = line.split(b"\t", 2)
                dst.write(b"\t".join((name, str(int(pos) - start + 1).encode(), rest)))
                n_loci += 1
    return n_loci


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
    """One seeded independent GONE2 run on the group's data."""
    status = {"group": group, "run": run_no, "seed": run_seed(cfg, group, run_no)}
    return _gone2(cfg, binary, vcf, threads, outdir, last_attempt, status)


def bootstrap(cfg: dict, binary: Path, vcf: Path, index: Path, group: str, replicate: int, threads: int,
              outdir: Path, last_attempt: bool) -> int:
    """One bootstrap replicate: the group's kept blocks drawn with replacement (seed
    derived from the group and replicate number), renumbered as distinct
    chromosomes, and one seeded GONE2 run on them."""
    kept = [r for r in read_tsv(index) if r["kept"] == "True"]
    outdir.mkdir(parents=True, exist_ok=True)
    if len(kept) < MIN_BLOCKS:  # the same for every replicate of the group: no GONE2 run, no retry
        status = {"group": group, "replicate": replicate, "status": SKIPPED,
                  "reason": f"{len(kept)} blocks hold SNPs over at least {MIN_CHROMOSOME_CM:g} cM, fewer than "
                            f"{MIN_BLOCKS}"}
        (outdir / "status.json").write_text(json.dumps(status, indent=1) + "\n")
        return 0
    seed = global_seed(cfg)
    block_seed = derive_seed(seed, "gone2-blocks", group, replicate)
    drawn = draw(len(kept), block_seed)
    data = outdir / "replicate.vcf"
    n_loci = write_replicate(vcf, kept, drawn, data)
    if n_loci > MAX_LOCI:
        print(f"WARNING: gone2: {group}: bootstrap replicate {replicate} holds {n_loci} SNPs, more than the "
              f"{MAX_LOCI} loci GONE2's default build reads (rebuild it with a larger MAXLOCI)", file=sys.stderr)
    status = {"group": group, "replicate": replicate, "seed": derive_seed(seed, "gone2-bootstrap", group, replicate),
              "block_seed": block_seed, "blocks": [int(kept[i]["block"]) for i in drawn]}
    try:
        return _gone2(cfg, binary, data, threads, outdir, last_attempt, status)
    finally:
        data.unlink(missing_ok=True)


def _gone2(cfg: dict, binary: Path, vcf: Path, threads: int, outdir: Path, last_attempt: bool,
           status: dict) -> int:
    """GONE2 on `vcf` with status["seed"]; the run is kept with its three files (the
    robustness statistic reads d2 and STATS). A run that fails on its last attempt is
    recorded as failed; before that it fails, so Snakemake retries it with more memory."""
    outdir.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run(command(cfg, binary, vcf.resolve(), outdir / "run", status["seed"], threads),
                          cwd=outdir, capture_output=True, text=True, check=False)
    (outdir / "gone2.log").write_text(proc.stdout + proc.stderr)
    files = [output_file(cfg, outdir, kind) for kind in OUTPUTS]
    ok = proc.returncode == 0 and all(f.exists() for f in files) and bool(read_ne(files[0]))
    if not ok and not last_attempt:
        print(proc.stdout + proc.stderr, file=sys.stderr)
        return 1
    (outdir / "status.json").write_text(json.dumps({**status, "status": "ok" if ok else "failed"}, indent=1) + "\n")
    return 0


# ---- gather -----------------------------------------------------------------------------------
def _successful(cfg: dict, group: str, dirs: dict, what: str, rundir: Path) -> list:
    """Keys of `dirs` whose run succeeded; stops below params.gone2.min_success_fraction."""
    s = ANALYSIS.settings(cfg)
    ok = [k for k, d in dirs.items() if json.loads((d / "status.json").read_text())["status"] == "ok"]
    if len(ok) < s["min_success_fraction"] * len(dirs):
        raise SystemExit(f"gone2: {group}: only {len(ok)} of {len(dirs)} {what} succeeded, fewer than "
                         f"params.gone2.min_success_fraction ({s['min_success_fraction']}); see the run logs "
                         f"in {rundir}")
    return ok


def _matrix(path: Path, ne: dict[str, dict[int, float]]) -> list[int]:
    """Generation x run matrix of Ne; returns the generations."""
    generations = sorted(set().union(*(set(v) for v in ne.values())))
    write_tsv(path, ["generation", *ne], [{"generation": g, **{k: v.get(g) for k, v in ne.items()}}
                                          for g in generations])
    return generations


def group_mode(cfg: dict, rundir: Path, group: str, mode: str) -> str:
    """The group's effective mode: "runs" when its bootstrap replicates were skipped
    (too few blocks holding SNPs over 20 cM), so its point runs give mean and t-interval."""
    if mode == "bootstrap":
        first = replicate_dir(rundir, group, replicate_numbers(cfg)[0]) / "status.json"
        if json.loads(first.read_text())["status"] == SKIPPED:
            return "runs"
    return mode


def estimate(mode: str, values: list[float], spread: list[float]) -> tuple[float, float, float]:
    """(estimate, low, high): runs mode, the mean and 95% t-interval of `values`;
    bootstrap mode, the median of `values` and percentiles 2.5 and 97.5 of `spread`."""
    if mode == "bootstrap":
        return (statistics.median(values), *percentile_interval(spread))
    return t_interval(values)


def gather(cfg: dict, group: str, rundir: Path, mode: str, out_runs: Path, out_summary: Path,
           out_bootstrap: Path | None = None) -> None:
    """Matrix of the independent runs (and of the bootstrap replicates) and the
    summary: per generation the mean and 95% t-interval of the runs (runs mode), or
    the median of the full-data runs with the bootstrap percentiles 2.5 and 97.5."""
    runs = {f"r{i}": run_dir(rundir, group, i) for i in run_numbers(cfg, mode)}
    ne = {k: read_ne(output_file(cfg, runs[k], "Ne")) for k in _successful(cfg, group, runs, "runs", rundir)}
    generations = _matrix(out_runs, ne)
    used = group_mode(cfg, rundir, group, mode)
    boot: dict[str, dict[int, float]] = {}
    if used == "bootstrap":
        reps = {f"b{i}": replicate_dir(rundir, group, i) for i in replicate_numbers(cfg)}
        boot = {k: read_ne(output_file(cfg, reps[k], "Ne"))
                for k in _successful(cfg, group, reps, "bootstrap replicates", rundir)}
    elif mode == "bootstrap":
        print(f"WARNING: gone2: {group}: fewer than {MIN_BLOCKS} blocks hold SNPs over at least "
              f"{MIN_CHROMOSOME_CM:g} cM, no block bootstrap: mean and t-interval of the {len(ne)} independent "
              "runs instead", file=sys.stderr)
    if out_bootstrap is not None:
        _matrix(out_bootstrap, boot)
    gen_time = cfg["species"].get("generation_time")
    rows = []
    for g in generations:
        values = [v[g] for v in ne.values() if g in v]
        est, low, high = estimate(used, values, [v[g] for v in boot.values() if g in v])
        rows.append({"generation": g, "years": g * gen_time if gen_time else None, "n_runs": len(values),
                     "ne": est, "ne_low": low, "ne_high": high, "interval": INTERVALS[used]})
    write_tsv(out_summary, ["generation", "years", "n_runs", "ne", "ne_low", "ne_high", "interval"], rows)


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


def robustness(cfg: dict, groups: list[str], rundir: Path, mode: str, out: Path) -> None:
    """G on the successful independent runs of every group (never on bootstrap
    replicates): per generation the mean and 95% t-interval over runs (runs mode) or
    the median and percentiles 2.5 and 97.5 over the full-data runs (bootstrap mode),
    with the means of n, theta and Ne."""
    s = ANALYSIS.settings(cfg)
    gen_time = cfg["species"].get("generation_time")
    rows = []
    for group in groups:
        used = group_mode(cfg, rundir, group, mode)
        per_gen: dict[int, list[dict]] = {}
        for i in run_numbers(cfg, mode):
            outdir = run_dir(rundir, group, i)
            if json.loads((outdir / "status.json").read_text())["status"] != "ok":
                continue
            for r in run_g(cfg, outdir):
                per_gen.setdefault(r["generation"], []).append(r)
        for g, rs in sorted(per_gen.items()):
            values = [r["g"] for r in rs]
            est, low, high = estimate(used, values, values)
            rows.append({"group": group, "generation": g, "years": g * gen_time if gen_time else None,
                         "n_runs": len(rs), **{k: sum(r[k] for r in rs) / len(rs) for k in ("n", "theta", "ne")},
                         "g": est, "g_low": low, "g_high": high, "reliability": reliability(est, s["g_thresholds"])})
    write_tsv(out, ["group", "generation", "years", "n_runs", "n", "theta", "ne", "g", "g_low", "g_high",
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
    bl = sub.add_parser("blocks")
    bl.add_argument("--vcf", required=True, type=Path)
    bl.add_argument("--out", required=True, type=Path)
    r = sub.add_parser("run")
    r.add_argument("--run", required=True, type=int)
    b = sub.add_parser("bootstrap")
    b.add_argument("--replicate", required=True, type=int)
    b.add_argument("--blocks", required=True, type=Path)
    for x in (r, b):
        x.add_argument("--binary", required=True, type=Path)
        x.add_argument("--vcf", required=True, type=Path)
        x.add_argument("--group", required=True)
        x.add_argument("--threads", type=int, default=1)
        x.add_argument("--outdir", required=True, type=Path)
        x.add_argument("--attempt", type=int, default=1)
        x.add_argument("--max-attempts", type=int, default=1)
    g = sub.add_parser("gather")
    g.add_argument("--group", required=True)
    g.add_argument("--rundir", required=True, type=Path)
    g.add_argument("--runs", required=True, type=Path)
    g.add_argument("--summary", required=True, type=Path)
    g.add_argument("--bootstrap", type=Path)
    rb = sub.add_parser("robustness")
    rb.add_argument("--groups", nargs="+", required=True)
    rb.add_argument("--rundir", required=True, type=Path)
    rb.add_argument("--out", required=True, type=Path)
    rp = sub.add_parser("plot-robustness")
    rp.add_argument("--table", required=True, type=Path)
    f = sub.add_parser("plot")
    for x in (rp, f):
        x.add_argument("--summaries", nargs="+", required=True, type=Path)
        x.add_argument("--groups", nargs="+", required=True)
        x.add_argument("--colors", required=True, type=Path)
        x.add_argument("--figdir", required=True, type=Path)
    for x in (g, rb):
        x.add_argument("--mode", required=True, choices=UNCERTAINTY)
    for x in (p, bl, r, b, g, rb, rp, f):
        x.add_argument("--config-json", required=True)
    a = ap.parse_args(argv)
    cfg = json.loads(a.config_json)
    if a.cmd == "prepare":
        prepare(cfg, a.group, a.bcfs, a.vcf, a.chromosomes)
    elif a.cmd == "blocks":
        from .inputcheck import chromosome_lengths
        index_blocks(cfg, a.vcf, plan(cfg, chromosome_lengths(cfg))[1], a.out)
    elif a.cmd == "run":
        return run(cfg, a.binary, a.vcf, a.group, a.run, a.threads, a.outdir, a.attempt >= a.max_attempts)
    elif a.cmd == "bootstrap":
        return bootstrap(cfg, a.binary, a.vcf, a.blocks, a.group, a.replicate, a.threads, a.outdir,
                         a.attempt >= a.max_attempts)
    elif a.cmd == "gather":
        gather(cfg, a.group, a.rundir, a.mode, a.runs, a.summary, a.bootstrap)
    elif a.cmd == "robustness":
        robustness(cfg, a.groups, a.rundir, a.mode, a.out)
    elif a.cmd == "plot-robustness":
        from .plots.gone2 import plot_robustness
        plot_robustness(cfg, a.table, dict(zip(a.groups, a.summaries)), a.colors, a.figdir)
    else:
        from .plots.gone2 import plot
        plot(cfg, dict(zip(a.groups, a.summaries)), a.colors, a.figdir)
    return 0
