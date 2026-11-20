"""Benchmark summary and resources through the workflow: the summary written at
the end of a run (shown by the dashboard, without rebuilding it forever), the
per-rule overrides of resources.rules, and the retries of the local profile with
memory growing per attempt (on a small Snakefile that fails for lack of memory)."""
import subprocess
from pathlib import Path

import pytest
import yaml

from conftest import snakemake_executable
from moira.tables import read_tsv

REPO = Path(__file__).resolve().parent.parent


def make_cfg(tmp_path, synthetic, **extra):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ["pca"]
    cfg["filters"] = {"pca": {"ld": None}}  # the synthetic genome is too small for LD pruning
    cfg["figures"] = {"dpi": 72}
    cfg.update(extra)
    tmp_path.mkdir(parents=True, exist_ok=True)
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return cfg, p


def results(cfg) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"]


@pytest.fixture(scope="module")
def ran(run_snakemake, synthetic, tmp_path_factory):
    cfg, p = make_cfg(tmp_path_factory.mktemp("bench"), synthetic,
                      resources={"rules": {"structure_pca_run": {"threads": 2, "mem_mb": 3000}}})
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg, p


def test_a_run_writes_the_benchmark_summary_per_rule(ran):
    cfg, _ = ran
    rows = {r["rule"]: r for r in read_tsv(results(cfg) / "benchmark_summary.tsv")}
    assert rows["structure_pca_run"]["jobs"] == "1"
    assert rows["structure_pca_run"]["threads"] == "2" and rows["structure_pca_run"]["mem_mb"] == "3000"
    assert rows["prep_mask"]["jobs"] == "3"  # one per chromosome
    assert rows["prep_input_check"]["threads"] == "1"
    assert all(float(r["s_total"]) >= 0 for r in rows.values())
    assert "dashboard" not in rows and "(no rule of this workflow)" not in rows


def test_the_dashboard_shows_the_summary_and_the_runs_settle(ran, run_snakemake):
    cfg, p = ran
    summary = results(cfg) / "benchmark_summary.tsv"
    res = run_snakemake(p)  # the summary written after the first run's page: the page is rebuilt
    assert res.returncode == 0, res.stdout + res.stderr
    assert 'id="benchmarks"' in (results(cfg) / "dashboard.html").read_text()
    written = summary.stat().st_mtime_ns
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "Nothing to be done" in res.stdout + res.stderr
    assert summary.stat().st_mtime_ns == written


def test_resources_rules_override_a_rules_threads_and_memory(run_snakemake, synthetic, tmp_path):
    _cfg, p = make_cfg(tmp_path, synthetic,
                       resources={"rules": {"structure_pca_run": {"threads": 3, "mem_mb": 12345}}})
    res = run_snakemake(p, "--dry-run", "--cores", "8")
    out = res.stdout + res.stderr
    assert res.returncode == 0, out
    job = out.split("rule structure_pca_run:", 1)[1].split("\n\n", 1)[0]
    assert "threads: 3" in job and "mem_mb=12345" in job


def test_an_unknown_rule_in_resources_rules_is_refused(run_snakemake, synthetic, tmp_path):
    _cfg, p = make_cfg(tmp_path, synthetic, resources={"rules": {"structure_pca_rnu": {"threads": 2}}})
    res = run_snakemake(p, "--dry-run")
    out = res.stdout + res.stderr
    assert res.returncode != 0
    assert "resources.rules: no rule named structure_pca_rnu in this workflow" in out and "structure_pca_run" in out


def test_an_analysis_may_not_ask_for_more_than_five_attempts(run_snakemake, synthetic, tmp_path):
    _cfg, p = make_cfg(tmp_path, synthetic, analyses=["admixture"],
                       tools={"admixture": str(REPO / "tests" / "bin" / "fake_admixture")},
                       params={"admixture": {"retries": 5}})
    res = run_snakemake(p, "--dry-run")
    assert res.returncode != 0
    assert "params.admixture.retries: must be an integer from 0 to 4 (5 attempts at most" in res.stdout + res.stderr


OOM_SNAKEFILE = """
import sys
sys.path.insert(0, {lib!r})
from moira.resources import apply_overrides, attempt_mem

rule oom:
    output: "done.txt"
    resources: mem_mb=attempt_mem(1000)
    # a job that fails unless it is given at least `need` MB, recording each attempt
    shell: "echo {{resources.mem_mb}} >> attempts.txt; test {{resources.mem_mb}} -ge {need}; touch {{output}}"

apply_overrides(workflow.rules, config)
"""


def run_oom(tmp_path, need, rules=None):
    (tmp_path / "Snakefile").write_text(OOM_SNAKEFILE.format(lib=str(REPO / "workflow" / "lib"), need=need))
    (tmp_path / "cfg.yaml").write_text(yaml.safe_dump({"resources": {"rules": rules or {}}}))
    res = subprocess.run([snakemake_executable(), "--profile", str(REPO / "profiles" / "local"),
                          "--configfile", "cfg.yaml", "--cores", "1"],
                         cwd=tmp_path, capture_output=True, text=True, check=False)
    attempts = (tmp_path / "attempts.txt").read_text().split()
    return res, attempts


def test_a_job_failing_for_memory_is_retried_with_more_memory(tmp_path):
    res, attempts = run_oom(tmp_path, need=3000)
    assert res.returncode == 0, res.stdout + res.stderr
    assert attempts == ["1000", "2000", "3000"]


def test_a_job_gets_five_attempts_at_most(tmp_path):
    res, attempts = run_oom(tmp_path, need=6000)
    assert res.returncode != 0
    assert attempts == ["1000", "2000", "3000", "4000", "5000"]


def test_an_overridden_memory_still_grows_per_attempt(tmp_path):
    res, attempts = run_oom(tmp_path, need=5000, rules={"oom": {"mem_mb": 2500}})
    assert res.returncode == 0, res.stdout + res.stderr
    assert attempts == ["2500", "5000"]
