"""Population groups, contrasts, minimum-size policy and sample renaming."""
from __future__ import annotations

import csv
import re
from itertools import permutations
from pathlib import Path

from .analyses import ANALYSES
from .config import ConfigError

ID_COLUMN = "code"


def read_table(path: str | Path) -> list[dict]:
    path = Path(path)
    if not path.is_file():
        raise ConfigError(f"input.metadata.table: file not found: {path}")
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows or ID_COLUMN not in rows[0]:
        raise ConfigError(f"{path}: the sample metadata table needs a tab-separated "
                          f"'{ID_COLUMN}' column")
    return rows


def read_exclusions(path: str | Path | None) -> set[str]:
    if not path:
        return set()
    p = Path(path)
    if not p.is_file():
        raise ConfigError(f"input.metadata.exclude: file not found: {p}")
    return {l.strip() for l in p.read_text().splitlines() if l.strip() and not l.startswith("#")}


# group names become file names, wildcard values and parts of contrast names (A_vs_B)
GROUP_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


def check_group_name(name: str, column: str) -> None:
    if not GROUP_NAME.match(name) or "_vs_" in name:
        raise ConfigError(
            f"group '{name}' (grouping column '{column}'): group names may only contain letters, "
            "digits, '.', '-' and '_', start with a letter or digit, and not contain '_vs_'; "
            "rename it in the metadata table and set a display name with figures.labels")


def derive_groups(rows: list[dict], column: str, exclude: set[str]) -> dict[str, list[str]]:
    """Distinct values of `column` after removing excluded samples -> member codes."""
    if column not in rows[0]:
        raise ConfigError(f"grouping column '{column}' is not in the sample metadata table "
                          f"(columns: {', '.join(rows[0])})")
    seen: set[str] = set()
    groups: dict[str, list[str]] = {}
    for row in rows:
        code = row[ID_COLUMN]
        if code in seen:
            raise ConfigError(f"sample code '{code}' appears more than once in the metadata table")
        seen.add(code)
        if code in exclude:
            continue
        value = (row[column] or "").strip()
        if not value:
            raise ConfigError(f"sample '{code}' has an empty value in grouping column '{column}'")
        groups.setdefault(value, []).append(code)
    for g in groups:
        check_group_name(g, column)
    return {g: groups[g] for g in sorted(groups)}


def contrasts(groups) -> list[str]:
    """All ordered pairs of distinct groups, named A_vs_B."""
    return [f"{a}_vs_{b}" for a, b in permutations(sorted(groups), 2)]


def contrast_groups(contrast: str) -> tuple[str, str]:
    """The two groups of a contrast A_vs_B, A first."""
    a, b = contrast.split("_vs_")
    return a, b


def symmetric_contrasts(contrasts: list[str], groups: list[str]) -> list[str]:
    """For a symmetric analysis: of the contrasts A_vs_B and B_vs_A between kept
    groups, only A_vs_B with A before B."""
    kept = set(groups)
    out = []
    for c in contrasts:
        a, b = contrast_groups(c)
        if a in kept and b in kept and a < b:
            out.append(c)
    return out


def group_policy(analysis: str, groups: dict[str, list[str]], min_size: int) -> dict[str, str]:
    """Per group: 'run', 'warn' (runs with a warning) or 'skip' for an analysis."""
    mode = ANALYSES[analysis].get("small_groups")
    out = {}
    for g, members in groups.items():
        small = len(members) < min_size
        out[g] = mode if (mode and small) else "run"
    return out


def policy_messages(analysis: str, groups, min_size: int) -> list[str]:
    msgs = []
    for g, status in group_policy(analysis, groups, min_size).items():
        if status == "skip":
            msgs.append(f"{analysis}: group '{g}' has {len(groups[g])} samples (< {min_size}); skipped")
        elif status == "warn":
            msgs.append(f"{analysis}: group '{g}' has {len(groups[g])} samples (< {min_size}); "
                        "results are computed but unreliable")
    return msgs


def apply_rename(vcf_samples: list[str], rename: dict | None) -> dict[str, str]:
    """Map VCF sample names to metadata codes (identity when no rename given)."""
    rename = rename or {}
    if "table" in rename:
        mapping = dict(rename["table"])
    elif "regex" in rename:
        pat, rep = re.compile(rename["regex"]), rename.get("replacement", "")
        mapping = {s: pat.sub(rep, s) for s in vcf_samples}
    else:
        mapping = {}
    out = {s: mapping.get(s, s) for s in vcf_samples}
    seen: dict[str, str] = {}
    for old, new in out.items():
        if new in seen:
            raise ConfigError(f"sample renaming gives the same name '{new}' to '{seen[new]}' and '{old}'")
        seen[new] = old
    return out


def read_rename(cfg: dict) -> dict | None:
    """Rename settings from the config, with a rename table file read in."""
    rn = cfg["input"]["vcf"].get("rename")
    if not rn:
        return None
    if "table" in rn:
        p = Path(rn["table"])
        if not p.is_file():
            raise ConfigError(f"input.vcf.rename.table: file not found: {p}")
        table = {}
        for line in p.read_text().splitlines():
            if line.strip():
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 2:
                    raise ConfigError(f"{p}: malformed rename line {line!r} (expected '<old>\\t<new>')")
                table[cols[0]] = cols[1]
        return {"table": table}
    return rn


def load_groups(cfg: dict) -> dict[str, list[str]]:
    md = cfg["input"]["metadata"]
    rows = read_table(md["table"])
    return derive_groups(rows, md["grouping_column"], read_exclusions(md.get("exclude")))
