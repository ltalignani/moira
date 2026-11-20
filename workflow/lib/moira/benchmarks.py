"""Benchmark summary: Snakemake's per-job benchmark files (results/<dataset>/
benchmarks/) aggregated per rule, next to the threads and memory each rule asks
for, to retune the resource defaults (resources.rules) after a run.

A benchmark file is matched to the rule whose benchmark path it fits (the most
specific when several fit). Memory (max_rss) is NA for jobs too short to be
sampled; those count in `jobs` but not in `rss_measured`. Snakemake writes no
benchmark for a failed job: a job that failed for lack of memory and was retried
shows only its successful attempt (and one that never succeeded, none)."""
from __future__ import annotations

import csv
import re
import statistics
from pathlib import Path

from .resources import first_attempt
from .tables import fmt, read_tsv

COLUMNS = ["rule", "jobs", "threads", "mem_mb", "s_total", "s_median", "s_max", "max_rss_mb", "rss_measured",
           "cpu_time_total", "mean_load_median"]
NO_RULE = "(no rule of this workflow)"
WILDCARD = re.compile(r"\{[^{}]+\}")


def _pattern(template: str) -> re.Pattern:
    parts = WILDCARD.split(template)
    return re.compile("^" + "[^/]+".join(re.escape(p) for p in parts) + "$")


def _number(x: str | None) -> float | None:
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def _rule_of(rel: str, patterns: list[tuple[int, str, re.Pattern]]) -> str:
    for _, name, pat in patterns:
        if pat.match(rel):
            return name
    return NO_RULE


def _values(jobs: list[dict], key: str) -> list[float]:
    return [v for j in jobs if (v := _number(j.get(key))) is not None]


def _first_row(path: Path) -> dict | None:
    """The measures of one job, None for an unreadable file (never stops the summary)."""
    try:
        rows = read_tsv(path)
    except (OSError, UnicodeDecodeError, csv.Error):
        return None
    return rows[0] if rows else None


def summary(bench_dir: Path, rules: dict[str, dict], leave_out: tuple[str, ...] = ()) -> list[dict]:
    """One row per rule with benchmark files. `rules`: name -> benchmark (path
    template relative to bench_dir, wildcards in braces), threads, mem_mb (first
    attempt); `leave_out`: rules matched but not reported. Rows by decreasing
    total runtime."""
    # most literal characters first: prep_mask_median.tsv before prep_mask.{chrom}.tsv
    patterns = sorted(((len(WILDCARD.sub("", r["benchmark"])), name, _pattern(r["benchmark"]))
                       for name, r in rules.items()), key=lambda t: -t[0])
    jobs: dict[str, list[dict]] = {}
    for f in sorted(Path(bench_dir).rglob("*.tsv")):
        row = _first_row(f)
        if row:
            jobs.setdefault(_rule_of(f.relative_to(bench_dir).as_posix(), patterns), []).append(row)
    out = []
    for name, js in jobs.items():
        if name in leave_out:
            continue
        secs, rss, cpu, load = (_values(js, k) for k in ("s", "max_rss", "cpu_time", "mean_load"))
        spec = rules.get(name, {})
        out.append({"rule": name, "jobs": len(js), "threads": spec.get("threads"), "mem_mb": spec.get("mem_mb"),
                    "s_total": round(sum(secs), 6), "s_median": statistics.median(secs) if secs else None,
                    "s_max": max(secs) if secs else None, "max_rss_mb": max(rss) if rss else None,
                    "rss_measured": len(rss), "cpu_time_total": round(sum(cpu), 6) if cpu else None,
                    "mean_load_median": statistics.median(load) if load else None})
    return sorted(out, key=lambda r: (-r["s_total"], r["rule"]))


def workflow_summary(rules, bench_dir: Path, leave_out: tuple[str, ...] = ()) -> list[dict]:
    """The summary for the workflow's rules (Snakemake Rule objects), each matched
    by its benchmark path under bench_dir."""
    prefix = str(bench_dir) + "/"
    specs = {r.name: {"benchmark": str(r.benchmark)[len(prefix):], **first_attempt(r)}
             for r in rules if r.benchmark and str(r.benchmark).startswith(prefix)}
    return summary(bench_dir, specs, leave_out)


def write_summary(path: Path, rows: list[dict]) -> bool:
    """Write the summary unless the file already holds the same; True when written
    (a file left alone does not make the dashboard rebuild)."""
    text = "\t".join(COLUMNS) + "\n" + "".join("\t".join(fmt(r[c]) for c in COLUMNS) + "\n" for r in rows)
    path = Path(path)
    if path.is_file() and path.read_text() == text:
        return False
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return True
