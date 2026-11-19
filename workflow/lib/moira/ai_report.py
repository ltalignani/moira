"""AI report (optional module `ai_report`): per analysis category, a draft text
written by the configured AI provider (moira.ai_providers) from aggregated
result tables only.

What leaves the machine is built here (`payload`): the result tables the
category's analyses declare for the dashboard, minus every table that holds a
sample identifier (in a cell, a column name or its file name), coordinates or a
column of individual metadata; tables longer than `max_table_rows` are reduced to
a summary per column; parameters that name files or samples and notes that name
samples are left out; group names are replaced by aliases (group1, group2... in
group order) unless `send_group_names` is set. The exact request is saved next to
the draft, and `dry_run` stops there (no call, no key needed).

The draft is marked AI-generated and comes with a provenance file (provider,
model, prompt version, input hash, timestamp). It is never an input to another
analysis. A request already answered (same hash) is answered from the cache
instead of calling again, unless `regenerate` is set."""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import os
import re
import statistics
import sys
from pathlib import Path

from .ai_providers import PROVIDERS, base_url_problem, call
from .analyses import CATEGORIES
from .config import ConfigError
from .groups import ID_COLUMN, read_table
from .tables import read_tsv

DEFAULTS = {"send_group_names": False, "max_calls": 4, "max_output_tokens": 2000, "max_table_rows": 100,
            "dry_run": False, "regenerate": False}
PROMPT_VERSION = "1"
SYSTEM_PROMPT = (
    "You are helping a population geneticist draft the results section for one category of analyses "
    "(structure, diversity, demography or selection) of a population-genomics study. You receive only "
    "aggregated result tables as JSON: the analyses run, the parameters they used, their notes, their "
    "tables (long tables reduced to per-column summaries), the validation status against earlier results "
    "when available, and the tables that were withheld for privacy. Write a concise draft in Markdown: "
    "what each analysis shows, with the numbers that support it, and the caveats (small groups, failed or "
    "missing validation, summarised tables). Do not speculate beyond the data, do not invent values, and say "
    "when the tables are not enough to conclude. Groups may be named by aliases (group1, group2...): keep them.")
COORDINATES = {"lat", "lon", "lng", "long", "latitude", "longitude", "coordinates"}
VALIDATION_COLUMNS = ["analysis", "class", "chrom", "status", "max_difference"]
# a value naming a file: a path, or a name ending in an extension (genes.gff, cohort.vcf.gz)
FILE_NAME = re.compile(r"/|\\|\.[A-Za-z][A-Za-z0-9]{0,4}$")


def output_files(category: str) -> dict[str, str]:
    """File names of one category's request, draft and provenance (in the AI report directory)."""
    return {"request": f"{category}.request.json", "draft": f"{category}.md",
            "provenance": f"{category}.provenance.json"}


def ai_cfg(cfg: dict) -> dict:
    """The `ai` config with its defaults (the model's default depends on the provider)."""
    ai = {**DEFAULTS, **(cfg.get("ai") or {})}
    ai["model"] = ai.get("model") or PROVIDERS[ai["provider"]].default_model
    return ai


def key_env(cfg: dict) -> str:
    """The environment variable holding the provider's key."""
    return PROVIDERS[cfg["ai"]["provider"]].key_env


def validate(cfg: dict) -> None:
    ai = cfg.get("ai") or {}
    provider = PROVIDERS[ai["provider"]]
    missing = [k for k in provider.required if not ai.get(k)]
    if missing:
        raise ConfigError(f"ai: the {provider.name} provider needs " + " and ".join(f"ai.{k}" for k in missing)
                          + " (OpenAI-compatible service, no default)")
    if ai.get("base_url") and (problem := base_url_problem(ai["base_url"])):
        raise ConfigError(problem)


# --- what is sent -------------------------------------------------------------

def _words(names, before: str = "A-Za-z0-9") -> re.Pattern:
    """Any of `names` standing as a whole word (not inside a longer word or number)."""
    return re.compile(rf"(?<![{before}])(" + "|".join(re.escape(n) for n in sorted(names, key=len, reverse=True))
                      + r")(?![A-Za-z0-9])(?!\.\d)")


class Aliases:
    """Group names replaced by group1, group2... wherever they stand as a whole
    word (cells, column names, file names, contrasts A_vs_B; never inside a number,
    for a group named with digits), or kept as they are."""

    def __init__(self, groups: list[str], keep: bool):
        self.names = list(groups) if keep else [f"group{i + 1}" for i in range(len(groups))]
        self.mapping = dict(zip(groups, self.names))
        self.pattern = None if keep or not groups else _words(groups, before="A-Za-z0-9.")

    def __call__(self, x):
        if isinstance(x, str) and self.pattern:
            return self.pattern.sub(lambda m: self.mapping[m.group(1)], x)
        if isinstance(x, list):
            return [self(v) for v in x]
        if isinstance(x, dict):
            return {self(k): self(v) for k, v in x.items()}
        return x


class SampleIds:
    """Finds sample identifiers in text: a code with a letter anywhere as a whole
    word (S001_vs_S002, S001.bam), a code of digits only as a whole value (it
    would otherwise match numbers)."""

    def __init__(self, codes: set[str]):
        self.exact = codes
        worded = [c for c in codes if re.search(r"[A-Za-z]", c)]
        self.pattern = _words(worded) if worded else None

    def __call__(self, text) -> bool:
        text = str(text)
        return text in self.exact or bool(self.pattern and self.pattern.search(text))


def _number(s: str) -> float | None:
    try:
        return float(s)
    except ValueError:
        return None


def _summary(columns: list[str], rows: list[dict]) -> dict:
    out = {}
    for c in columns:
        cells = [r[c] for r in rows if r[c] != ""]
        nums = [_number(v) for v in cells]
        if cells and all(n is not None for n in nums):
            out[c] = {"n": len(nums), "min": min(nums), "median": statistics.median(nums), "max": max(nums)}
        else:
            out[c] = {"distinct": len(set(cells))}
    return out


def _safe_settings(x, names_sample: SampleIds):
    """Settings minus the values that name files (they may reveal user names) or samples."""
    def keep(v):
        return not (isinstance(v, str) and (FILE_NAME.search(v) or names_sample(v)))
    if isinstance(x, dict):
        return {k: _safe_settings(v, names_sample) for k, v in x.items() if keep(v)}
    if isinstance(x, list):
        return [_safe_settings(v, names_sample) for v in x if keep(v)]
    return x


def _name(path: str, results: Path) -> str:
    try:
        return Path(path).resolve().relative_to(results.resolve()).as_posix()
    except ValueError:
        return Path(path).name


def _table(path: str, name: str, names_sample: SampleIds, private_columns: set[str], max_rows: int,
           alias: Aliases) -> tuple[dict | None, str | None]:
    """One table as sent, or None and why it is withheld."""
    rows = read_tsv(Path(path))
    columns = list(rows[0]) if rows else []
    if names_sample(name) or any(names_sample(c) for c in columns) \
            or any(names_sample(v) for r in rows for v in r.values()):
        return None, "per-sample table (holds sample identifiers)"
    private = [c for c in columns if c.lower() in private_columns]
    if private:
        return None, f"coordinates or individual metadata (column {private[0]})"
    if len(rows) > max_rows:
        return {"name": name, "columns": alias(columns), "rows_total": len(rows),
                "summary": alias(_summary(columns, rows))}, None
    return {"name": name, "columns": alias(columns), "rows": [alias([r[c] for c in columns]) for r in rows]}, None


def payload(spec: dict) -> dict:
    """Everything sent for one category. `spec`: category, entries (the category's
    dashboard entries: analysis, title, tables, settings, notes), results (directory
    the table names are given from), groups, metadata (the sample metadata table)
    and grouping_column, send_group_names, max_table_rows, validation (the
    validation report, or None)."""
    meta = read_table(spec["metadata"])
    names_sample = SampleIds({r[ID_COLUMN] for r in meta})
    private_columns = {c.lower() for c in meta[0] if c != spec["grouping_column"]} | COORDINATES
    alias = Aliases(spec["groups"], spec["send_group_names"])
    results = Path(spec["results"])
    analyses, withheld = [], []
    for e in spec["entries"]:
        tables = []
        for path in e["tables"]:
            raw_name = _name(path, results)
            name = alias(raw_name)
            table, reason = _table(path, raw_name, names_sample, private_columns, spec["max_table_rows"], alias)
            if table:
                tables.append({**table, "name": name})
            else:
                withheld.append({"name": "(a file named after a sample)" if names_sample(raw_name) else name,
                                 "reason": reason})
        analyses.append({"analysis": e["analysis"], "title": alias(e["title"]),
                         "settings": alias(_safe_settings(e["settings"], names_sample)),
                         "notes": alias([n for n in e["notes"] if not names_sample(n)]), "tables": tables})
    validation = None
    if spec.get("validation") and Path(spec["validation"]).is_file():
        analysis_names = {e["analysis"] for e in spec["entries"]}
        validation = {"columns": VALIDATION_COLUMNS,
                      "rows": [alias([r.get(c, "") for c in VALIDATION_COLUMNS])
                               for r in read_tsv(Path(spec["validation"])) if r["analysis"] in analysis_names]}
    return {"category": CATEGORIES.get(spec["category"], spec["category"]), "groups": alias.names,
            "analyses": analyses, "validation": validation, "withheld": withheld}


def request(ai: dict, content: dict) -> dict:
    """The exact request body sent to the provider (never holds the key)."""
    user = ("Aggregated results of the " + content["category"] + " analyses (JSON):\n\n"
            + json.dumps(content, indent=1, ensure_ascii=False))
    return PROVIDERS[ai["provider"]].body(ai, SYSTEM_PROMPT, user)


def input_hash(body: dict) -> str:
    return "sha256:" + hashlib.sha256(json.dumps(body, sort_keys=True).encode()).hexdigest()


# --- the draft ----------------------------------------------------------------

def draft_markdown(title: str, text: str, prov: dict) -> str:
    return (f"# AI-generated draft: {title}\n\n"
            f"> **AI-generated draft, not reviewed.** Written by {prov['provider']} ({prov['model']}) from "
            f"aggregated result tables only, prompt version {prov['prompt_version']}, {prov['timestamp']}. "
            "Check every statement against the results before using it.\n\n"
            + text.strip() + "\n")


def draft(spec: dict, ai: dict, outdir: Path, cache_dir: Path, key: str | None) -> None:
    """Writes the category's request, then (unless dry_run) its draft and provenance."""
    files = {k: outdir / v for k, v in output_files(spec["category"]).items()}
    content = payload(spec)
    body = request(ai, content)
    outdir.mkdir(parents=True, exist_ok=True)
    files["request"].write_text(json.dumps(body, indent=1, ensure_ascii=False) + "\n")
    if ai["dry_run"]:
        print(f"ai_report dry run: the request for {content['category']} would be sent to {ai['provider']} "
              f"at {PROVIDERS[ai['provider']].url(ai)}:")
        print(json.dumps(body, indent=1, ensure_ascii=False))
        return
    digest = input_hash(body)
    cached = cache_dir / f"{digest.split(':')[1]}.json"
    if cached.is_file() and not ai["regenerate"]:
        hit = json.loads(cached.read_text())
        text, prov = hit["text"], hit["provenance"]
    else:
        if not key:
            raise SystemExit(f"ai_report: {PROVIDERS[ai['provider']].key_env} is not set")
        text, model = call(ai, body, key)
        prov = {"provider": ai["provider"], "model": model, "requested_model": body["model"],
                "prompt_version": PROMPT_VERSION, "input_hash": digest,
                "timestamp": datetime.datetime.now(datetime.UTC).isoformat(timespec="seconds"),
                "max_output_tokens": ai["max_output_tokens"], "ai_generated": True}
        cache_dir.mkdir(parents=True, exist_ok=True)
        cached.write_text(json.dumps({"text": text, "provenance": prov}))
    files["draft"].write_text(draft_markdown(content["category"], text, prov))
    files["provenance"].write_text(json.dumps(prov, indent=1) + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--spec-json", required=True)
    ap.add_argument("--config-json", required=True)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--cache-dir", required=True, type=Path)
    a = ap.parse_args(argv)
    cfg = json.loads(a.config_json)
    draft(json.loads(a.spec_json), ai_cfg(cfg), a.outdir, a.cache_dir, os.environ.get(key_env(cfg)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
