"""Validation against reference results the user supplies.

Manifest (YAML, versioned per dataset, references never copied) lists entries:
  analysis, class (A deterministic | B stochastic | C intentional divergence),
  output (Moira file, relative to results/<dataset>/), reference (path),
  kind (pca_coords | table), plus tolerances (rtol, atol, min_correlation,
  key, columns, sign_invariant) and, for class C, `divergence` (an id of
  docs/divergences.md). Only a failed class A check makes validation fail;
  any other problem is a report line (status warn, divergent or error).
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np
import yaml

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


def run_manifest(manifest: Path, results: Path, register: Path, enabled: list[str]) -> list[dict]:
    """One report row per manifest entry; problems become rows with status 'error',
    never exceptions, so the report is always written."""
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
            rows.append(_run_entry(e, base, Path(results), known, enabled))
        except Exception as exc:  # noqa: BLE001 - a broken entry must not hide the others
            rows.append(_error(e, f"{type(exc).__name__}: {exc}"))
    return rows


def write_report(rows: list[dict], outdir: Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    cols = ["analysis", "class", "status", "max_difference", "detail"]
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
    a = ap.parse_args(argv)
    if not a.manifest:
        write_report([{"analysis": "manifest", "class": "-", "status": "error", "max_difference": "",
                       "detail": "validation.manifest is not set in the config"}], a.outdir)
        print("validation.manifest is not set in the config", file=sys.stderr)
        return 1
    rows = run_manifest(a.manifest, a.results, a.register, json.loads(a.analyses))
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
