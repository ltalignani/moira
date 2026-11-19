"""Phasing (optional module `phasing`): SHAPEIT5 phase_common estimates the
haplotypes of every group sample together, one whole-chromosome run per
chromosome, on the unmasked raw biallelic stage. The result is the phased
stage, a haplotype source of the haplotype-based analyses (moira.haplotypes).

Per chromosome: the genetic map (linear, from a constant recombination rate, or
that chromosome's points of a map file in Moira's format), one
phase_common run (seed derived from the global seed), then the calls missing in
the input set back to `.|.` and the site count checked; a one-row summary table.
"""
from __future__ import annotations

import argparse
import contextlib
import itertools
import json
import math
import subprocess
import sys
import time
from pathlib import Path

from .haplotypes import needs_haplotypes
from .inputcheck import read_fai
from .params import Analysis, raise_if, selected_chromosomes
from .seeds import derive_seed, global_seed
from .tables import write_tsv

# SHAPEIT5's own defaults: threads 1 keeps a seed reproducible (more threads do not)
ANALYSIS = Analysis("phasing", {"threads": 1, "ne": 15000, "pbwt_mac": 5, "seed_check": False})
MIN_SAMPLES = 50  # phase_common refuses fewer samples per run


def validate(cfg: dict) -> None:
    found = ANALYSIS.problems(cfg, positive=("threads", "ne", "pbwt_mac"))
    seed_check = ANALYSIS.settings(cfg)["seed_check"]
    if not isinstance(seed_check, bool):
        found.append(f"params.phasing.seed_check: must be true or false (got {seed_check!r})")
    raise_if(found)


def sample_problem(groups: dict[str, list[str]]) -> str | None:
    """Every group sample is phased in one run per chromosome: a message when
    they are fewer than SHAPEIT5 accepts."""
    n = sum(len(m) for m in groups.values())
    if n >= MIN_SAMPLES:
        return None
    return (f"analysis 'phasing': the groups hold {n} samples in all, and SHAPEIT5 phase_common refuses "
            f"fewer than {MIN_SAMPLES} per run (no reference panel)")


def phased_chromosomes(cfg: dict) -> list[str]:
    """The chromosomes some enabled haplotype-based analysis reads (the phased
    stage is built on demand for them only), in genome order."""
    wanted = {c for a in cfg["analyses"] if needs_haplotypes(a)
              for c in selected_chromosomes(cfg, (cfg.get("params") or {}).get(a) or {})}
    return [c for c in cfg["genome"]["chromosomes"] if c in wanted]


def map_file(cfg: dict) -> Path | None:
    """The genetic map file (species.recombination_rate: {map: path}), or None
    for a constant rate."""
    rate = (cfg.get("species") or {}).get("recombination_rate")
    return Path(rate["map"]) if isinstance(rate, dict) else None


def run_seed(cfg: dict, chrom: str) -> int:
    """Seed of the run that forms the phased stage of `chrom` (never SHAPEIT5's
    fixed default). Keyed by chromosome name, so the chromosome list does not
    matter."""
    return derive_seed(global_seed(cfg), "phasing", chrom, 1)


def check_seed(cfg: dict, chrom: str) -> int:
    """Seed of the second run of `chrom` when seed_check is on (its output only
    measures the disagreement; run 1 forms the phased stage)."""
    return derive_seed(global_seed(cfg), "phasing", chrom, 2)


def _het_alleles(call: str) -> tuple[str, str] | None:
    """The two alleles of a phased heterozygous call, else None."""
    a, sep, b = call.partition(":")[0].partition("|")
    return (a, b) if sep and a != b and "." not in (a, b) else None


def switch_rate(reference, other) -> float | None:
    """Switch rate of `other` against `reference` (see switch_counts): switches /
    pairs, None without any pair."""
    switches, pairs = switch_counts(reference, other)
    return switches / pairs if pairs else None


def switch_counts(reference, other) -> tuple[int, int]:
    """(switches, pairs) of `other` against `reference`: aligned sites, each a
    list of GT calls per sample. Per sample, at its heterozygous calls phased in
    both (same alleles), a switch is a change of phase relative to `reference`
    between two consecutive such calls; pairs counts the consecutive calls, over
    every sample. ValueError when the two do not hold as many sites or samples."""
    agreed: dict[int, bool] = {}  # per sample: `other` had `reference`'s phase at its last het call
    switches = pairs = 0
    for ref_calls, oth_calls in zip(reference, other, strict=True):
        for i, (r, o) in enumerate(zip(ref_calls, oth_calls, strict=True)):
            ra, oa = _het_alleles(r), _het_alleles(o)
            if ra is None or oa is None or set(ra) != set(oa):
                continue
            agrees = ra == oa
            if i in agreed:
                pairs += 1
                switches += agrees != agreed[i]
            agreed[i] = agrees
    return switches, pairs


def linear_map(chrom: str, length: int, rate: float) -> str:
    """SHAPEIT5 genetic map (header `pos chr cM`) of a constant recombination
    rate (per base per generation): two points, position 1 and `length`,
    cM = position x rate x 100."""
    rows = [f"{pos} {chrom} {pos * rate * 100:.9f}" for pos in (1, length)]
    return "pos chr cM\n" + "\n".join(rows) + "\n"


MAP_HEADER = ["chrom", "pos", "cM"]  # Moira's genetic map format: one TSV, every chromosome


def _read_map(path: Path) -> tuple[dict[str, list[tuple[int, float, str]]], list[str]]:
    """Points per chromosome of a map in Moira's format, (pos, cM, cM as written),
    in file order, and the problems that stop the file from being read."""
    path = Path(path)
    if not path.is_file():
        return {}, [f"genetic map not found: {path}"]
    points: dict[str, list[tuple[int, float, str]]] = {}
    with open(path) as fh:
        if fh.readline().rstrip("\n").split("\t") != MAP_HEADER:
            return {}, [f"genetic map {path}: the header must be {' '.join(MAP_HEADER)} (tab-separated)"]
        for n, line in enumerate(fh, start=2):
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            try:
                if len(f) != 3 or not math.isfinite(float(f[2])):
                    raise ValueError
                points.setdefault(f[0], []).append((int(f[1]), float(f[2]), f[2]))
            except ValueError:
                return {}, [(f"genetic map {path}, line {n}: expected chrom, an integer position and a finite "
                             f"cM, tab-separated: {line.rstrip()!r}")]
    return points, []


def map_problems(path: Path, chroms: list[str]) -> list[str]:
    """Problems of a genetic map file in Moira's format (header `chrom pos cM`)
    for phasing `chroms`: positions and cM must be non-decreasing per chromosome
    and every chromosome of `chroms` present."""
    points, problems = _read_map(path)
    if problems:
        return problems
    for chrom, pts in points.items():
        for what, col in (("positions", 0), ("cM", 1)):
            drop = next(((a, b) for a, b in itertools.pairwise(pts) if b[col] < a[col]), None)
            if drop:
                (p0, c0, _), (p1, c1, _) = drop
                problems.append(f"genetic map {path}: {what} decrease on {chrom} "
                                f"({c0:g} cM at {p0}, then {c1:g} cM at {p1})")
    absent = [c for c in chroms if c not in points]
    if absent:
        problems.append(f"genetic map {path} lacks phased chromosome(s): {', '.join(absent)}")
    return problems


def chromosome_map(path: Path, chrom: str) -> str:
    """The SHAPEIT5 genetic map (header `pos chr cM`) of `chrom`, from a map file
    in Moira's format (checked at workflow start by map_problems)."""
    points, problems = _read_map(path)
    if problems:
        raise ValueError(problems[0])
    rows = [f"{pos} {chrom} {cm}" for pos, _cm, cm in points[chrom]]
    return "pos chr cM\n" + "\n".join(rows) + "\n"


class OutputMismatch(Exception):
    """The phased output does not hold the samples or the sites of the input, in order."""


def check_samples(before: list[str], after: list[str]) -> None:
    """The phased output must hold the input's samples in the same order (the
    calls are matched by column)."""
    if before != after:
        raise OutputMismatch(f"the phased output holds other samples or another order than its input "
                             f"({len(before)} samples before phasing, {len(after)} after)")


def _missing(call: str) -> bool:
    """A diploid call with either allele missing (SHAPEIT5 imputes it)."""
    return "." in call.partition(":")[0]


def restore_missing(before, after, counts: dict):
    """The phased records (VCF fields) with the calls missing in the input set
    back to `.|.`. `before` and `after` are the records of the input and of the
    output of phase_common, which must hold the same sites in the same order
    (OutputMismatch otherwise). `counts` gets sites and missing_restored."""
    counts.update(sites=0, missing_restored=0)
    for rec in after:
        src = next(before, None)
        if src is None:
            rest = sum(1 for _ in after)
            raise OutputMismatch(f"{counts['sites']} sites before phasing, {counts['sites'] + rest + 1} after")
        if (src[0], src[1]) != (rec[0], rec[1]):
            raise OutputMismatch(f"phased output differs from its input at {src[0]} position {src[1]} "
                               f"(output: {rec[0]} position {rec[1]})")
        counts["sites"] += 1
        for i, call in enumerate(src[9:], start=9):
            if _missing(call):
                _gt, sep, extra = rec[i].partition(":")
                rec[i] = ".|." + sep + extra
                counts["missing_restored"] += 1
        yield rec
    rest = sum(1 for _ in before)
    if rest:
        raise OutputMismatch(f"{counts['sites'] + rest} sites before phasing, {counts['sites']} after")


# seed_disagreement: switch rate of the seed check's run against the phased stage, empty without it
SUMMARY_COLUMNS = ["chrom", "samples", "sites", "missing_restored", "map", "seed", "threads", "seconds",
                   "seed_disagreement"]


def _header(lines) -> list[str]:
    """The header lines of a VCF stream, up to and including #CHROM."""
    out = []
    for line in lines:
        out.append(line)
        if line.startswith("#CHROM"):
            return out
    raise OutputMismatch("no #CHROM header line")


def _fields(lines):
    return (line.rstrip("\n").split("\t") for line in lines if not line.startswith("#"))


def _disagreement(stage: Path, check: Path, chrom: str) -> float | None:
    """Switch rate of the seed check's output against the phased stage (whose
    restored missing calls are skipped); None, with a message, when the two do
    not hold the same sites."""
    def calls(path):
        return subprocess.Popen(["bcftools", "query", "-f", "[%GT\t]\n", str(path)], stdout=subprocess.PIPE,
                                text=True)

    with calls(stage) as a, calls(check) as b:
        try:
            rate = switch_rate((line.rstrip("\t\n").split("\t") for line in a.stdout),
                               (line.rstrip("\t\n").split("\t") for line in b.stdout))
        except ValueError:
            print(f"seed check of {chrom}: its output does not hold the sites or samples of the phased stage; "
                  "no disagreement", file=sys.stderr)
            return None
    if a.returncode or b.returncode:
        print(f"seed check of {chrom}: bcftools failed; no disagreement", file=sys.stderr)
        return None
    return rate


def run(cfg: dict, binary: str, chrom: str, src: Path, out: Path, summary: Path, threads: int, log: Path) -> None:
    """Phase `chrom` of `src` (the raw biallelic stage, AC/AN filled, indexed) into
    `out` (indexed BCF) and write its summary row to `summary`."""
    s = ANALYSIS.settings(cfg)
    out.parent.mkdir(parents=True, exist_ok=True)
    gmap, raw_out = out.with_suffix(".gmap"), out.with_suffix(".shapeit5.bcf")
    map_path = map_file(cfg)
    if map_path:
        gmap.write_text(chromosome_map(map_path, chrom))
        map_used = f"genetic map file {map_path}"
    else:
        rate = cfg["species"]["recombination_rate"]
        gmap.write_text(linear_map(chrom, read_fai(Path(cfg["input"]["reference"]))[chrom], rate))
        map_used = f"constant rate {rate:g}"
    seed = run_seed(cfg, chrom)
    check_out, check_log = out.with_suffix(".seed_check.bcf"), log.with_suffix(".seed_check" + log.suffix)

    def phase(run_seed_: int, output: Path, run_log: Path) -> int:
        """One phase_common run of `chrom`; its exit status."""
        cmd = [binary, "--input", str(src), "--region", chrom, "--map", str(gmap), "--output", str(output),
               "--seed", str(run_seed_), "--thread", str(threads), "--hmm-ne", str(s["ne"]),
               "--pbwt-mac", str(s["pbwt_mac"]), "--log", str(run_log)]
        print("running: " + " ".join(cmd), file=sys.stderr)
        done = subprocess.run(cmd, capture_output=True, text=True, errors="replace", check=False)
        sys.stderr.write(done.stdout[-5000:] + done.stderr[-5000:])
        return done.returncode

    start = time.monotonic()
    try:
        code = phase(seed, raw_out, log)
        if code:
            raise SystemExit(f"SHAPEIT5 phase_common failed on {chrom} (exit {code}); see {log}")
        seconds = round(time.monotonic() - start, 1)
        counts = {}
        with subprocess.Popen(["bcftools", "view", "-Ov", str(src)], stdout=subprocess.PIPE, text=True) as before, \
                subprocess.Popen(["bcftools", "view", "-Ov", str(raw_out)], stdout=subprocess.PIPE,
                                 text=True) as after, \
                subprocess.Popen(["bcftools", "view", "-Ob", "-o", str(out)], stdin=subprocess.PIPE,
                                 text=True) as writer:
            header = _header(after.stdout)
            names = header[-1].rstrip("\n").split("\t")[9:]
            try:
                check_samples(_header(before.stdout)[-1].rstrip("\n").split("\t")[9:], names)
                writer.stdin.writelines(header)
                for rec in restore_missing(_fields(before.stdout), _fields(after.stdout), counts):
                    writer.stdin.write("\t".join(rec) + "\n")
            except OutputMismatch as exc:
                writer.kill()
                raise SystemExit(f"phased stage of {chrom}: {exc}") from None
            finally:
                with contextlib.suppress(BrokenPipeError):  # a killed writer
                    writer.stdin.close()
        if before.returncode or after.returncode or writer.returncode:
            raise SystemExit(f"phased stage of {chrom}: bcftools failed")
        subprocess.run(["bcftools", "index", "-f", str(out)], check=True)
        disagreement = None
        if s["seed_check"]:  # never fails the run: a failed check leaves the column empty
            code = phase(check_seed(cfg, chrom), check_out, check_log)
            if code:
                print(f"seed check of {chrom}: SHAPEIT5 failed (exit {code}), no disagreement; see {check_log}",
                      file=sys.stderr)
            else:
                disagreement = _disagreement(out, check_out, chrom)
    finally:
        gmap.unlink(missing_ok=True)
        raw_out.unlink(missing_ok=True)
        check_out.unlink(missing_ok=True)
    row = {"chrom": chrom, "samples": len(names), "sites": counts["sites"],
           "missing_restored": counts["missing_restored"], "map": map_used, "seed": seed,
           "threads": threads, "seconds": seconds, "seed_disagreement": disagreement}
    write_tsv(summary, SUMMARY_COLUMNS, [row])
    print(f"phased stage of {chrom}: " + ", ".join(f"{k} {row[k]}" for k in SUMMARY_COLUMNS[1:]), file=sys.stderr)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="phase one chromosome with SHAPEIT5 phase_common")
    ap.add_argument("--config-json", required=True)
    ap.add_argument("--binary", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--src", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--summary", type=Path, required=True)
    ap.add_argument("--threads", type=int, required=True)
    ap.add_argument("--shapeit5-log", type=Path, required=True)
    a = ap.parse_args(argv)
    run(json.loads(a.config_json), a.binary, a.chrom, a.src, a.out, a.summary, a.threads, a.shapeit5_log)
    return 0


if __name__ == "__main__":
    sys.exit(main())
