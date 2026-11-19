"""Validation against reference results the user supplies.

Manifest (YAML, versioned per dataset, references never copied) lists entries:
  analysis, class (A deterministic | B stochastic | C intentional divergence),
  output (Moira file, relative to results/<dataset>/), reference (path),
  kind (pca_coords | table), plus tolerances (rtol, atol, min_correlation,
  key, columns, sign_invariant) and, for class C, `divergence` (an id of
  docs/divergences.md). Only a failed class A check makes validation fail;
  any other problem is a report line (status warn, divergent or error).

Kind switch_error (analysis phasing, class B, no `output`): the phased stage
against `reference`, a phased VCF/BCF (trios, known haplotypes), on the samples
(by name) and sites (chrom, pos, ref, alt) the two share. One report row per
phased chromosome (column chrom), status `measured` (no threshold, so neither
pass nor warn), its switch error rate in max_difference:
per sample, at the heterozygous calls phased in both, a switch is a change of
phase relative to the reference between two consecutive such calls; rate =
switches / pairs of consecutive calls, over every sample. Computed in Moira
(moira.phasing.switch_counts, shared with the seed check), not by SHAPEIT5
`switch`, so it needs no other binary than bcftools. No threshold: a missing
or unreadable reference, no shared sample, a chromosome without a shared site
are rows with status warn.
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
import yaml

from .phasing import switch_counts

DEFAULT_RTOL = 1e-6
DEFAULT_ATOL = 1e-9


def register_ids(path: Path) -> set[str]:
    return {m.group(1).strip() for l in Path(path).read_text().splitlines()
            if (m := re.match(r"^## (.+)$", l))}


def _read(path: Path, key: str):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        raise ValueError(f"{path}: no data rows")
    if key not in rows[0]:
        raise ValueError(f"{path}: no '{key}' column")
    return rows


def _aligned(moira: Path, ref: Path, key: str, columns):
    """(keys, cols, A[n,k], B[n,k]) restricted to common keys, or a failure dict."""
    for p in (moira, ref):
        if not Path(p).is_file():
            return {"status": "fail", "max_difference": float("nan"), "detail": f"file not found: {p}"}
    try:
        a_rows, b_rows = _read(moira, key), _read(ref, key)
    except ValueError as exc:
        return {"status": "fail", "max_difference": float("nan"), "detail": str(exc)}
    a_by, b_by = {r[key]: r for r in a_rows}, {r[key]: r for r in b_rows}
    missing = sorted(set(a_by) ^ set(b_by))
    if missing:
        return {"status": "fail", "max_difference": float("nan"),
                "detail": f"rows differ between Moira and the reference: {', '.join(missing[:10])}"}
    if columns is None:
        columns = [c for c in a_rows[0] if c != key and c in b_rows[0]
                   and _numeric(a_rows[0][c]) and _numeric(b_rows[0][c])]
        pcs = [c for c in columns if re.fullmatch(r"PC\d+", c)]
        columns = pcs or columns
    keys = sorted(a_by)
    try:
        A = np.array([[float(a_by[k][c]) for c in columns] for k in keys])
        B = np.array([[float(b_by[k][c]) for c in columns] for k in keys])
    except (KeyError, ValueError) as exc:
        return {"status": "fail", "max_difference": float("nan"), "detail": f"cannot compare columns: {exc}"}
    if not columns:
        return {"status": "fail", "max_difference": float("nan"), "detail": "no numeric columns in common"}
    return keys, columns, A, B


def _max_relative(A, B) -> float:
    """Largest |A-B| relative to |B| (floored at DEFAULT_ATOL)."""
    return float(np.max(np.abs(A - B) / np.maximum(np.abs(B), DEFAULT_ATOL)))


def _numeric(x: str) -> bool:
    try:
        float(x)
        return True
    except ValueError:
        return False


def compare_table(moira: Path, ref: Path, key: str = "code", rtol: float = DEFAULT_RTOL,
                  atol: float = DEFAULT_ATOL, columns=None, sign_invariant: bool = False) -> dict:
    """Class A: numeric comparison; status pass/fail, max relative difference."""
    al = _aligned(moira, ref, key, columns)
    if isinstance(al, dict):
        return al
    _keys, cols, A, B = al
    bad = [c for j, c in enumerate(cols) if np.isnan(A[:, j]).any() or np.isnan(B[:, j]).any()]
    if bad:
        return {"status": "fail", "max_difference": float("nan"), "detail": f"NaN values in {', '.join(bad)}"}
    worst = 0.0
    ok = True
    for j in range(A.shape[1]):
        a, b = A[:, j], B[:, j]
        if sign_invariant and np.max(np.abs(a + b)) < np.max(np.abs(a - b)):
            b = -b
        rel = np.abs(a - b) / np.maximum(np.abs(b), atol)
        ok &= bool(np.all(np.abs(a - b) <= atol + rtol * np.abs(b)))
        worst = max(worst, float(rel.max()))
    return {"status": "pass" if ok else "fail", "max_difference": worst,
            "detail": f"{len(cols)} columns, rtol={rtol}" + (", up to axis sign" if sign_invariant else "")}


def _correlations(A, B):
    out = []
    for j in range(A.shape[1]):
        a, b = A[:, j], B[:, j]
        if a.std() and b.std():
            out.append(abs(float(np.corrcoef(a, b)[0, 1])))
        else:  # a constant column has no correlation: equal constants agree, otherwise not
            out.append(1.0 if np.allclose(a, b) else 0.0)
    return out


def compare_statistical(moira: Path, ref: Path, key: str = "code", min_correlation: float = 0.9,
                        columns=None) -> dict:
    """Class B: statistical agreement (|correlation| per column); never fails."""
    al = _aligned(moira, ref, key, columns)
    if isinstance(al, dict):
        return {**al, "status": "warn"}
    _k, _cols, A, B = al
    corr = _correlations(A, B)
    return {"status": "pass" if min(corr) >= min_correlation else "warn",
            "max_difference": _max_relative(A, B),
            "detail": f"min |correlation| {min(corr):.6f} (threshold {min_correlation})"}


def compare_divergent(moira: Path, ref: Path, divergence: str, key: str = "code", columns=None) -> dict:
    """Class C: qualitative comparison, always 'divergent', linked to the register."""
    al = _aligned(moira, ref, key, columns)
    link = f"docs/divergences.md#{divergence}"
    if isinstance(al, dict):
        # a missing or unreadable deliverable is not an "intentional divergence"
        return {"status": "warn", "max_difference": float("nan"), "detail": f"{al['detail']}; see {link}"}
    _k, _c, A, B = al
    corr = _correlations(A, B)
    return {"status": "divergent", "max_difference": _max_relative(A, B),
            "detail": f"min |correlation| {min(corr):.4f}; intentional divergence, see {link}"}


def _error(entry, message: str) -> dict:
    return {"analysis": str(entry.get("analysis", "?")) if isinstance(entry, dict) else "?",
            "class": str(entry.get("class", "?")).upper() if isinstance(entry, dict) else "?",
            "status": "error", "max_difference": "", "detail": message}


def _bcftools(*args: str) -> list[str]:
    """Output lines of a bcftools command; ValueError with its message when it fails."""
    done = subprocess.run(["bcftools", *args], capture_output=True, text=True, check=False)
    if done.returncode:
        raise ValueError((done.stderr.strip().splitlines() or [f"bcftools exit {done.returncode}"])[-1])
    return done.stdout.splitlines()


def _gts_by_site(path: Path, chrom: str, columns: list[int]) -> dict[tuple[str, str, str], list[str]]:
    """{(pos, ref, alt): GT of the samples at `columns`} of `chrom` in `path`
    (read by region when indexed, else streamed: a reference need not be indexed)."""
    indexed = any(Path(f"{path}.{ext}").is_file() for ext in ("csi", "tbi"))
    rows = _bcftools("query", "-r" if indexed else "-t", chrom, "-f", "%POS\t%REF\t%ALT[\t%GT]\n", str(path))
    out = {}
    for line in rows:
        f = line.split("\t")
        out[(f[0], f[1], f[2])] = [f[3 + i] for i in columns]
    return out


def switch_error(stage: dict[str, Path], reference: Path) -> list[dict]:
    """Kind switch_error (module docstring): rows (chrom, status, max_difference,
    detail) of the phased stage `stage` ({chrom: BCF}, every chromosome holding
    the same samples) against `reference`."""
    def warn(detail, chrom=""):
        return {"chrom": chrom, "status": "warn", "max_difference": "", "detail": detail}

    if not stage:
        return []
    if not Path(reference).is_file():
        return [warn(f"reference not found: {reference}")]
    try:
        ref_samples = _bcftools("query", "-l", str(reference))
        stage_samples = _bcftools("query", "-l", str(next(iter(stage.values()))))
    except ValueError as exc:
        return [warn(f"cannot read the reference {reference} or the phased stage: {exc}")]
    shared = [s for s in stage_samples if s in ref_samples]
    if not shared:
        return [warn(f"no sample shared by the phased stage and the reference {reference}")]
    ref_columns, stage_columns = [ref_samples.index(s) for s in shared], [stage_samples.index(s) for s in shared]
    rows = []
    for chrom, bcf in stage.items():
        try:
            reference_gts = _gts_by_site(reference, chrom, ref_columns)
            phased_gts = _gts_by_site(bcf, chrom, stage_columns)
        except ValueError as exc:
            rows.append(warn(f"cannot read the reference {reference} or the phased stage: {exc}", chrom))
            continue
        sites = [k for k in phased_gts if k in reference_gts]
        switches, pairs = switch_counts([reference_gts[k] for k in sites], [phased_gts[k] for k in sites])
        counts = f"{len(shared)} shared samples, {len(sites)} shared sites"
        if not sites:
            rows.append(warn(f"no site shared with the reference ({len(shared)} shared samples)", chrom))
        elif not pairs:
            rows.append(warn(f"no pair of consecutive heterozygous calls phased in both ({counts})", chrom))
        else:
            rows.append({"chrom": chrom, "status": "measured", "max_difference": switches / pairs,
                         "detail": f"switch error rate {switches / pairs:.4f}, {switches} switches over "
                                   f"{pairs} pairs of consecutive heterozygous calls ({counts})"})
    return rows


def _switch_error_entry(e: dict, base: Path, enabled: list[str], stage: dict[str, Path]) -> list[dict]:
    # always class B: even a misdeclared entry never fails validation
    row = {"analysis": str(e.get("analysis", "?")), "class": "B"}
    if row["analysis"] != "phasing" or str(e.get("class", "")).upper() != "B":
        return [{**_error(e, "a switch_error entry is analysis phasing, class B"), **row}]
    if "reference" not in e:
        return [{**_error(e, "manifest entry lacks 'reference'"), **row}]
    if "phasing" not in enabled:
        return [{**row, "status": "skipped", "max_difference": "", "detail": "analysis not enabled"}]
    if not stage:
        return [{**row, "status": "skipped", "max_difference": "",
                 "detail": "no phased stage (phasing did not run: no haplotype-based analysis)"}]
    ref = Path(e["reference"])
    return [{**row, **r} for r in switch_error(stage, ref if ref.is_absolute() else base / ref)]


def _run_entry(e: dict, base: Path, results: Path, known: set[str], enabled: list[str]) -> dict:
    for field in ("analysis", "class", "output", "reference"):
        if field not in e:
            return _error(e, f"manifest entry lacks '{field}'")
    cls = str(e["class"]).upper()
    row = {"analysis": e["analysis"], "class": cls}
    if cls not in ("A", "B", "C"):
        return _error(e, f"unknown class {e['class']!r}")
    if cls == "C" and e.get("divergence") not in known:
        return _error(e, "class C entry must cite a divergence registered in docs/divergences.md "
                         f"(got {e.get('divergence')!r})")
    if e["analysis"] not in enabled:
        return {**row, "status": "skipped", "max_difference": "", "detail": "analysis not enabled"}
    moira, ref = Path(results) / e["output"], Path(e["reference"])
    ref = ref if ref.is_absolute() else base / ref
    key, columns = e.get("key", "code"), e.get("columns")
    if cls == "A":
        r = compare_table(moira, ref, key=key, rtol=e.get("rtol", DEFAULT_RTOL),
                          atol=e.get("atol", DEFAULT_ATOL), columns=columns,
                          sign_invariant=e.get("kind") == "pca_coords" or e.get("sign_invariant", False))
    elif cls == "B":
        r = compare_statistical(moira, ref, key=key, min_correlation=e.get("min_correlation", 0.9),
                                columns=columns)
    else:
        r = compare_divergent(moira, ref, e["divergence"], key=key, columns=columns)
    return {**row, **r}


def run_manifest(manifest: Path, results: Path, register: Path, enabled: list[str],
                 phased_stage: dict[str, Path] | None = None) -> list[dict]:
    """One report row per manifest entry (per phased chromosome for switch_error,
    `phased_stage` being {chrom: BCF}, empty when phasing does not run); problems
    become rows with status 'error', never exceptions, so the report is always
    written."""
    try:
        spec = yaml.safe_load(Path(manifest).read_text()) or {}
        entries = spec.get("references") or []
        if not isinstance(entries, list):
            raise ValueError("'references' must be a list")  # noqa: TRY004 - reported as a manifest error row
    except (OSError, yaml.YAMLError, ValueError, AttributeError) as exc:
        return [{"analysis": "manifest", "class": "-", "status": "error", "max_difference": "",
                 "detail": f"cannot read manifest {manifest}: {exc}"}]
    base, known = Path(manifest).parent, register_ids(register)
    rows = []
    for e in entries:
        if not isinstance(e, dict):
            rows.append(_error({}, "manifest entry is not a mapping"))
            continue
        try:
            if e.get("kind") == "switch_error":
                rows += _switch_error_entry(e, base, enabled, phased_stage or {})
            else:
                rows.append(_run_entry(e, base, Path(results), known, enabled))
        except Exception as exc:  # noqa: BLE001 - a broken entry must not hide the others
            rows.append(_error(e, f"{type(exc).__name__}: {exc}"))
    return rows


def write_report(rows: list[dict], outdir: Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    cols = ["analysis", "class", "chrom", "status", "max_difference", "detail"]  # chrom: switch_error rows
    with open(outdir / "report.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        fh.writelines("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", type=Path)
    ap.add_argument("--results", required=True, type=Path)
    ap.add_argument("--register", required=True, type=Path)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--status", required=True, type=Path)
    ap.add_argument("--analyses", default="[]")
    ap.add_argument("--phased-stage", default="{}", help="JSON {chrom: BCF} of the phased stage")
    a = ap.parse_args(argv)
    if not a.manifest:
        write_report([{"analysis": "manifest", "class": "-", "status": "error", "max_difference": "",
                       "detail": "validation.manifest is not set in the config"}], a.outdir)
        print("validation.manifest is not set in the config", file=sys.stderr)
        return 1
    rows = run_manifest(a.manifest, a.results, a.register, json.loads(a.analyses),
                        {c: Path(p) for c, p in json.loads(a.phased_stage).items()})
    write_report(rows, a.outdir)
    for r in rows:
        print(f"{r['analysis']}\t{r['class']}\t{r['status']}\t{r.get('max_difference', '')}\t{r.get('detail', '')}",
              file=sys.stderr)
    # only a class A check that fails (or cannot run) makes validation fail
    failed = [r for r in rows if r["class"] == "A" and r["status"] in ("fail", "error")]
    if failed:
        print(f"Validation FAILED: {len(failed)} class A check(s) failed", file=sys.stderr)
        return 1
    a.status.write_text("ok\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
