"""Validation harness: narrow tests on the comparison logic, and the
`validate` target observed through the workflow on PCA with a synthetic
reference."""
import csv
import shutil
from pathlib import Path

import numpy as np
import pytest
import yaml

from moira.validation import (compare_divergent, compare_statistical, compare_table,
                              register_ids, run_manifest)


def write_tsv(path, header, rows):
    path.write_text("\t".join(header) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return path


@pytest.fixture
def tables(tmp_path):
    rows = [(f"S{i}", float(i), float(-i) * 2.5) for i in range(1, 6)]
    return (write_tsv(tmp_path / "a.tsv", ["code", "PC1", "PC2"], rows),
            write_tsv(tmp_path / "b.tsv", ["code", "PC1", "PC2"], rows), rows, tmp_path)


# ---- class A comparisons ----------------------------------------------------------
def test_identical_tables_pass(tables):
    a, b, *_ = tables
    r = compare_table(a, b, key="code", rtol=1e-6)
    assert r["status"] == "pass" and r["max_difference"] == 0


def test_difference_above_tolerance_fails_and_reports_the_maximum(tables):
    a, b, rows, tmp = tables
    bad = [(c, x * 1.01 if c == "S3" else x, y) for c, x, y in rows]
    write_tsv(b, ["code", "PC1", "PC2"], bad)
    r = compare_table(a, b, key="code", rtol=1e-6)
    assert r["status"] == "fail" and abs(r["max_difference"] - 0.01 / 1.01) < 1e-9  # relative to the reference value


def test_difference_below_tolerance_passes(tables):
    a, b, rows, _ = tables
    write_tsv(b, ["code", "PC1", "PC2"], [(c, x * (1 + 1e-8), y) for c, x, y in rows])
    assert compare_table(a, b, key="code", rtol=1e-6)["status"] == "pass"


def test_sign_flip_per_component_is_accepted_when_requested(tables):
    a, b, rows, _ = tables
    write_tsv(b, ["code", "PC1", "PC2"], [(c, -x, y) for c, x, y in rows])
    assert compare_table(a, b, key="code", rtol=1e-6)["status"] == "fail"
    assert compare_table(a, b, key="code", rtol=1e-6, sign_invariant=True)["status"] == "pass"


def test_missing_rows_or_files_fail(tables):
    a, b, rows, tmp = tables
    write_tsv(b, ["code", "PC1", "PC2"], rows[:-1])
    r = compare_table(a, b, key="code", rtol=1e-6)
    assert r["status"] == "fail" and "S5" in r["detail"]
    assert compare_table(a, tmp / "nope.tsv", key="code", rtol=1e-6)["status"] == "fail"


# ---- class B ------------------------------------------------------------------------
def test_statistical_agreement_by_correlation(tables):
    a, b, rows, _ = tables
    write_tsv(b, ["code", "PC1", "PC2"], [(c, x + 0.01 * (i % 2), y) for i, (c, x, y) in enumerate(rows)])
    assert compare_statistical(a, b, key="code", min_correlation=0.9)["status"] == "pass"
    write_tsv(b, ["code", "PC1", "PC2"], [(c, [3, 1, 5, 2, 4][i], [1, 5, 2, 4, 3][i]) for i, (c, *_r) in enumerate(rows)])
    assert compare_statistical(a, b, key="code", min_correlation=0.9)["status"] == "warn"


def test_nan_and_empty_tables_fail_with_a_reason(tables):
    a, b, rows, tmp = tables
    write_tsv(b, ["code", "PC1", "PC2"], [(c, "nan" if c == "S2" else x, y) for c, x, y in rows])
    r = compare_table(a, b, key="code")
    assert r["status"] == "fail" and "NaN" in r["detail"]
    write_tsv(a, ["code", "PC1", "PC2"], [])
    write_tsv(b, ["code", "PC1", "PC2"], [])
    r = compare_table(a, b, key="code")
    assert r["status"] == "fail" and "no data rows" in r["detail"]


def test_default_tolerance_is_relative_1e_6(tables):
    a, b, rows, _ = tables
    write_tsv(b, ["code", "PC1", "PC2"], [(c, x * (1 + 5e-7), y) for c, x, y in rows])
    assert compare_table(a, b, key="code")["status"] == "pass"
    write_tsv(b, ["code", "PC1", "PC2"], [(c, x * (1 + 5e-6), y) for c, x, y in rows])
    assert compare_table(a, b, key="code")["status"] == "fail"


def test_constant_columns_agree_only_when_equal(tmp_path):
    rows = [(f"S{i}", float(i), 1.0) for i in range(1, 5)]
    a = write_tsv(tmp_path / "a.tsv", ["code", "PC1", "PC2"], rows)
    b = write_tsv(tmp_path / "b.tsv", ["code", "PC1", "PC2"], rows)
    assert compare_statistical(a, b, min_correlation=0.99)["status"] == "pass"
    write_tsv(b, ["code", "PC1", "PC2"], [(c, x, 2.0) for c, x, _y in rows])
    assert compare_statistical(a, b, min_correlation=0.99)["status"] == "warn"


def test_class_c_with_a_missing_moira_file_is_not_called_divergent(tables):
    a, b, _rows, tmp = tables
    r = compare_divergent(tmp / "nope.tsv", b, "weighted-froh")
    assert r["status"] == "warn" and "file not found" in r["detail"]


def test_manifest_problems_become_error_rows_not_exceptions(tmp_path, repo):
    m = tmp_path / "m.yaml"
    m.write_text(yaml.safe_dump({"references": [
        {"analysis": "pca", "class": "C", "output": "x", "reference": "y", "divergence": "nope"},
        {"analysis": "pca", "class": "Z", "output": "x", "reference": "y"},
        {"analysis": "pca", "class": "A"},
    ]}))
    rows = run_manifest(m, tmp_path, repo / "docs" / "divergences.md", ["pca"])
    assert [r["status"] for r in rows] == ["error"] * 3
    assert "nope" in rows[0]["detail"] and "Z" in rows[1]["detail"] and "output" in rows[2]["detail"]
    assert run_manifest(tmp_path / "missing.yaml", tmp_path, repo / "docs" / "divergences.md", [])[0]["status"] == "error"
    m.write_text("references:\n")
    assert run_manifest(m, tmp_path, repo / "docs" / "divergences.md", []) == []


# ---- register -------------------------------------------------------------------------
def test_register_lists_the_planned_divergences(repo):
    ids = register_ids(repo / "docs" / "divergences.md")
    assert {"doubleton-coverage", "weighted-froh", "shared-baypass-covariance",
            "permutation-panmixia", "gone2-vs-gone1", "generation-labels",
            "derived-seeds", "scikit-allel2-version"} <= ids


# ---- the validate target through the workflow --------------------------------------------
def pca_cfg(tmp_path, synthetic, manifest):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ["pca"]
    cfg["filters"] = {"pca": {"ld": None}}
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    cfg["validation"] = {"manifest": str(manifest)}
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return cfg, p


@pytest.fixture(scope="module")
def pca_results(run_snakemake, synthetic, tmp_path_factory):
    tmp = tmp_path_factory.mktemp("val")
    cfg, p = pca_cfg(tmp, synthetic, tmp / "manifest.yaml")
    (tmp / "manifest.yaml").write_text("references: []\n")
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"]


def manifest_for(tmp_path, entries):
    m = tmp_path / "manifest.yaml"
    m.write_text(yaml.safe_dump({"references": entries}))
    return m


def make_reference(pca_results, tmp_path, flip=(), scale=None):
    rows = list(csv.DictReader(open(pca_results / "structure/pca/pca_coords.tsv"), delimiter="\t"))
    pcs = [c for c in rows[0] if c.startswith("PC")]
    ref = tmp_path / "ref.tsv"
    with open(ref, "w") as fh:
        fh.write("\t".join(["code", *pcs]) + "\n")
        for r in rows:
            vals = []
            for c in pcs:
                v = float(r[c]) * (-1 if c in flip else 1)
                if scale and r["code"] == "S03" and c == "PC1":
                    v *= scale
                vals.append(repr(v))
            fh.write("\t".join([r["code"], *vals]) + "\n")
    return ref


def validate(run_snakemake, synthetic, pca_results, tmp_path, entries):
    manifest = manifest_for(tmp_path, entries)
    cfg, p = pca_cfg(tmp_path, synthetic, manifest)
    cfg["paths"] = {"results": str(pca_results.parent), "scratch": cfg["paths"]["scratch"]}
    p.write_text(yaml.safe_dump(cfg))
    stale = pca_results / "validation" / "report.tsv"
    if stale.exists():
        stale.unlink()  # never read a report left by a previous test
    res = run_snakemake(p, "validate", "--forcerun", "validate")
    report = pca_results / "validation" / "report.tsv"
    rows = list(csv.DictReader(open(report), delimiter="\t")) if report.exists() else None
    return res, rows


def test_class_a_pca_matches_up_to_axis_sign(run_snakemake, synthetic, pca_results, tmp_path):
    ref = make_reference(pca_results, tmp_path, flip=("PC2", "PC5"))
    res, rows = validate(run_snakemake, synthetic, pca_results, tmp_path, [
        {"analysis": "pca", "class": "A", "output": "structure/pca/pca_coords.tsv",
         "reference": str(ref), "kind": "pca_coords"}])
    assert res.returncode == 0, res.stdout + res.stderr
    assert rows[0]["analysis"] == "pca" and rows[0]["class"] == "A" and rows[0]["status"] == "pass"


def test_class_a_failure_exits_non_zero_but_still_writes_the_report(run_snakemake, synthetic, pca_results, tmp_path):
    ref = make_reference(pca_results, tmp_path, scale=1.05)
    res, rows = validate(run_snakemake, synthetic, pca_results, tmp_path, [
        {"analysis": "pca", "class": "A", "output": "structure/pca/pca_coords.tsv",
         "reference": str(ref), "kind": "pca_coords"}])
    assert res.returncode != 0
    assert rows is not None and rows[0]["status"] == "fail" and float(rows[0]["max_difference"]) > 0.01


def test_class_b_warns_on_a_wrong_reference_and_passes_on_a_right_one(run_snakemake, synthetic, pca_results, tmp_path):
    entry = {"analysis": "pca", "class": "B", "output": "structure/pca/pca_coords.tsv",
             "kind": "pca_coords", "min_correlation": 0.99}
    good = make_reference(pca_results, tmp_path)
    res, rows = validate(run_snakemake, synthetic, pca_results, tmp_path, [{**entry, "reference": str(good)}])
    assert res.returncode == 0 and rows[0]["status"] == "pass"
    bad = tmp_path / "bad.tsv"
    lines = good.read_text().splitlines()
    shuffled = [lines[0]] + [l.split("\t")[0] + "\t" + "\t".join(lines[(i + 3) % (len(lines) - 1) + 1].split("\t")[1:])
                             for i, l in enumerate(lines[1:])]
    bad.write_text("\n".join(shuffled) + "\n")
    res, rows = validate(run_snakemake, synthetic, pca_results, tmp_path, [{**entry, "reference": str(bad)}])
    assert res.returncode == 0 and rows[0]["status"] == "warn"


def test_class_b_and_c_only_warn_and_class_c_links_the_register(run_snakemake, synthetic, pca_results, tmp_path):
    ref = make_reference(pca_results, tmp_path, scale=3.0)  # wrong on purpose
    res, rows = validate(run_snakemake, synthetic, pca_results, tmp_path, [
        {"analysis": "pca", "class": "B", "output": "structure/pca/pca_coords.tsv",
         "reference": str(ref), "kind": "pca_coords", "min_correlation": 0.9999999},
        {"analysis": "pca", "class": "C", "output": "structure/pca/pca_coords.tsv",
         "reference": str(ref), "kind": "pca_coords", "divergence": "scikit-allel2-version"}])
    assert res.returncode == 0, res.stdout + res.stderr
    by = {r["class"]: r for r in rows}
    assert by["B"]["status"] == "warn"
    assert by["C"]["status"] == "divergent"
    assert "docs/divergences.md#scikit-allel2-version" in by["C"]["detail"]


def test_class_c_must_cite_a_registered_divergence(run_snakemake, synthetic, pca_results, tmp_path):
    ref = make_reference(pca_results, tmp_path)
    res, rows = validate(run_snakemake, synthetic, pca_results, tmp_path, [
        {"analysis": "pca", "class": "C", "output": "structure/pca/pca_coords.tsv",
         "reference": str(ref), "kind": "pca_coords", "divergence": "not-in-register"}])
    # reported as an error line; only a class A failure makes the target fail
    assert res.returncode == 0, res.stdout + res.stderr
    assert rows[0]["status"] == "error" and "not-in-register" in rows[0]["detail"]
