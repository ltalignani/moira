"""Validation against reference results the user supplies.

Manifest (YAML, versioned per dataset, references never copied) lists entries:
  analysis, class (A deterministic | B stochastic | C intentional divergence),
  output (Moira file, relative to results/<dataset>/), reference (path),
  kind (pca_coords | table), plus tolerances (rtol, atol, min_correlation,
  key, columns, sign_invariant) and, for class C, `divergence` (an id of
  docs/divergences.md). Only a failed class A check makes validation fail.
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
    if rows and key not in rows[0]:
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
    return keys, columns, A, B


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
    return [abs(float(np.corrcoef(A[:, j], B[:, j])[0, 1])) if A[:, j].std() and B[:, j].std() else 0.0
            for j in range(A.shape[1])]


def compare_statistical(moira: Path, ref: Path, key: str = "code", min_correlation: float = 0.9,
                        columns=None) -> dict:
    """Class B: statistical agreement (|correlation| per column); never fails."""
    al = _aligned(moira, ref, key, columns)
    if isinstance(al, dict):
        return {**al, "status": "warn"}
    _k, cols, A, B = al
    corr = _correlations(A, B)
    return {"status": "pass" if min(corr) >= min_correlation else "warn",
            "max_difference": float(np.max(np.abs(A - B))),
            "detail": f"min |correlation| {min(corr):.6f} (threshold {min_correlation})"}


def compare_divergent(moira: Path, ref: Path, divergence: str, key: str = "code", columns=None) -> dict:
    """Class C: qualitative comparison, always 'divergent', linked to the register."""
    al = _aligned(moira, ref, key, columns)
    link = f"docs/divergences.md#{divergence}"
    if isinstance(al, dict):
        return {"status": "divergent", "max_difference": float("nan"), "detail": f"{al['detail']}; see {link}"}
    _k, _c, A, B = al
    corr = _correlations(A, B)
    return {"status": "divergent", "max_difference": float(np.max(np.abs(A - B))),
            "detail": f"min |correlation| {min(corr):.4f}; intentional divergence, see {link}"}


def run_manifest(manifest: Path, results: Path, register: Path, enabled: list[str]) -> list[dict]:
    spec = yaml.safe_load(Path(manifest).read_text()) or {}
    base = Path(manifest).parent
    known = register_ids(register)
    rows = []
    for e in spec.get("references", []):
        cls = str(e["class"]).upper()
        row = {"analysis": e["analysis"], "class": cls}
        if cls not in ("A", "B", "C"):
            raise SystemExit(f"manifest: unknown class {e['class']!r} for {e['analysis']}")
        if cls == "C":
            if e.get("divergence") not in known:
                raise SystemExit(f"manifest: class C entry for {e['analysis']} must cite a divergence "
                                 f"registered in docs/divergences.md (got {e.get('divergence')!r})")
        if e["analysis"] not in enabled:
            rows.append({**row, "status": "skipped", "max_difference": "", "detail": "analysis not enabled"})
            continue
        moira, ref = Path(results) / e["output"], Path(e["reference"])
        ref = ref if ref.is_absolute() else base / ref
        key = e.get("key", "code")
        columns = e.get("columns")
        pca = e.get("kind") == "pca_coords"
        if cls == "A":
            r = compare_table(moira, ref, key=key, rtol=e.get("rtol", DEFAULT_RTOL),
                              atol=e.get("atol", DEFAULT_ATOL), columns=columns,
                              sign_invariant=pca or e.get("sign_invariant", False))
        elif cls == "B":
            r = compare_statistical(moira, ref, key=key, min_correlation=e.get("min_correlation", 0.9),
                                    columns=columns)
        else:
            r = compare_divergent(moira, ref, e["divergence"], key=key, columns=columns)
        rows.append({**row, **r})
    return rows


def write_report(rows: list[dict], outdir: Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    cols = ["analysis", "class", "status", "max_difference", "detail"]
    with open(outdir / "report.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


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
        print("validation.manifest is not set in the config", file=sys.stderr)
        return 1
    rows = run_manifest(a.manifest, a.results, a.register, json.loads(a.analyses))
    write_report(rows, a.outdir)
    for r in rows:
        print(f"{r['analysis']}\t{r['class']}\t{r['status']}\t{r.get('max_difference', '')}\t{r.get('detail', '')}",
              file=sys.stderr)
    failed = [r for r in rows if r["class"] == "A" and r["status"] == "fail"]
    if failed:
        print(f"Validation FAILED: {len(failed)} class A check(s) failed", file=sys.stderr)
        return 1
    a.status.write_text("ok\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
