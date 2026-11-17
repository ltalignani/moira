"""Phasing (optional module `phasing`): SHAPEIT5 phase_common estimates the
haplotypes of every group sample together, one whole-chromosome run per
chromosome, on the unmasked raw biallelic stage. The result is the phased
stage, a haplotype source of the haplotype-based analyses (moira.haplotypes).

Per chromosome: a linear genetic map from the constant recombination rate, one
phase_common run (seed derived from the global seed), then the calls missing in
the input set back to `.|.` and the site count checked; a one-row summary table.
"""
from __future__ import annotations

import argparse
import contextlib
import json
import subprocess
import sys
import time
from pathlib import Path

from .inputcheck import read_fai
from .params import Analysis, raise_if
from .seeds import derive_seed, global_seed
from .tables import write_tsv

# SHAPEIT5's own defaults: threads 1 keeps a seed reproducible (more threads do not)
ANALYSIS = Analysis("phasing", {"threads": 1, "ne": 15000, "pbwt_mac": 5})
MIN_SAMPLES = 50  # phase_common refuses fewer samples per run


def validate(cfg: dict) -> None:
    raise_if(ANALYSIS.problems(cfg, positive=("threads", "ne", "pbwt_mac")))


def sample_problem(groups: dict[str, list[str]]) -> str | None:
    """Every group sample is phased in one run per chromosome: a message when
    they are fewer than SHAPEIT5 accepts."""
    n = sum(len(m) for m in groups.values())
    if n >= MIN_SAMPLES:
        return None
    return (f"analysis 'phasing': the groups hold {n} samples in all, and SHAPEIT5 phase_common refuses "
            f"fewer than {MIN_SAMPLES} per run (no reference panel)")


def run_seed(cfg: dict, chrom: str) -> int:
    """Seed of the run that forms the phased stage of `chrom` (never SHAPEIT5's
    fixed default). Keyed by chromosome name, so the chromosome list does not
    matter."""
    return derive_seed(global_seed(cfg), "phasing", chrom, 1)


def linear_map(chrom: str, length: int, rate: float) -> str:
    """SHAPEIT5 genetic map (header `pos chr cM`) of a constant recombination
    rate (per base per generation): two points, position 1 and `length`,
    cM = position x rate x 100."""
    rows = [f"{pos} {chrom} {pos * rate * 100:.9f}" for pos in (1, length)]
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


SUMMARY_COLUMNS = ["chrom", "samples", "sites", "missing_restored", "map", "seed", "threads", "seconds"]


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


def run(cfg: dict, binary: str, chrom: str, src: Path, out: Path, summary: Path, threads: int, log: Path) -> None:
    """Phase `chrom` of `src` (the raw biallelic stage, AC/AN filled, indexed) into
    `out` (indexed BCF) and write its summary row to `summary`."""
    s = ANALYSIS.settings(cfg)
    rate = cfg["species"]["recombination_rate"]
    length = read_fai(Path(cfg["input"]["reference"]))[chrom]
    out.parent.mkdir(parents=True, exist_ok=True)
    gmap, raw_out = out.with_suffix(".gmap"), out.with_suffix(".shapeit5.bcf")
    gmap.write_text(linear_map(chrom, length, rate))
    seed = run_seed(cfg, chrom)
    cmd = [binary, "--input", str(src), "--region", chrom, "--map", str(gmap), "--output", str(raw_out),
           "--seed", str(seed), "--thread", str(threads), "--hmm-ne", str(s["ne"]),
           "--pbwt-mac", str(s["pbwt_mac"]), "--log", str(log)]
    print("running: " + " ".join(cmd), file=sys.stderr)
    start = time.monotonic()
    try:
        done = subprocess.run(cmd, capture_output=True, text=True, errors="replace", check=False)
        sys.stderr.write(done.stdout[-5000:] + done.stderr[-5000:])
        if done.returncode:
            raise SystemExit(f"SHAPEIT5 phase_common failed on {chrom} (exit {done.returncode}); see {log}")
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
    finally:
        gmap.unlink(missing_ok=True)
        raw_out.unlink(missing_ok=True)
    row = {"chrom": chrom, "samples": len(names), "sites": counts["sites"],
           "missing_restored": counts["missing_restored"], "map": f"constant rate {rate:g}", "seed": seed,
           "threads": threads, "seconds": seconds}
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
