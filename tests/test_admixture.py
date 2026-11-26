"""ADMIXTURE observed through the workflow on the synthetic dataset, with a
stand-in binary (tests/bin/fake_admixture) that has ADMIXTURE's command line
and output files."""
import os
import re

import pytest
import yaml

from admixture_support import FAKE, adm_dir, make_cfg, n_runs, table
from moira.seeds import derive_seed

PARAMS = {"subsets": 3, "subset_size": 200, "replicates": 2, "k_min": 1, "k_max": 3}
N_RUNS = n_runs(PARAMS)


def fake_cfg(tmp_path, synthetic, seed=11, **params):
    """Config running the stand-in binary with PARAMS, overridden by `params`."""
    return make_cfg(tmp_path, synthetic, {**PARAMS, **params}, seed=seed)


@pytest.fixture(scope="module")
def adm(run_snakemake, synthetic, tmp_path_factory):
    tmp = tmp_path_factory.mktemp("admixture")
    cfg, p = fake_cfg(tmp, synthetic)
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg, p


# ---- seeds ----------------------------------------------------------------------------
def test_derived_seeds_are_stable_and_distinct():
    a = derive_seed(11, "admixture", 1, 2, 3)
    assert a == derive_seed(11, "admixture", 1, 2, 3)
    assert len({derive_seed(11, "admixture", s, k, r) for s in range(3) for k in range(3) for r in range(3)}) == 27
    assert a != derive_seed(12, "admixture", 1, 2, 3)
    assert 0 < a < 2**31


# ---- through the workflow ----------------------------------------------------------------
def test_one_cross_validation_row_per_run(adm):
    cfg, _p = adm
    rows = table(adm_dir(cfg) / "admixture_cv.tsv")
    assert len(rows) == N_RUNS
    assert {(r["subset"], r["K"], r["replicate"]) for r in rows} == {
        (str(s), str(k), str(r)) for s in range(1, 4) for k in range(1, 4) for r in range(1, 3)}
    assert all(r["status"] == "ok" and float(r["cv_error"]) > 0 for r in rows)
    assert len({r["seed"] for r in rows}) == N_RUNS
    assert {r["seed"] for r in rows} == {
        str(derive_seed(11, "admixture", int(r["subset"]), int(r["K"]), int(r["replicate"]))) for r in rows}


def test_best_replicate_q_matrix_per_k(adm):
    cfg, _p = adm
    d = adm_dir(cfg)
    cv = table(d / "admixture_cv.tsv")
    for k in (1, 2, 3):
        q = table(d / f"admixture_Q_K{k}.tsv")
        assert len(q) == 30 and {"code", "group"} <= set(q[0])
        clusters = [f"Q{i}" for i in range(1, k + 1)]
        assert all(abs(sum(float(r[c]) for c in clusters) - 1) < 1e-3 for r in q)
        best = min((r for r in cv if r["K"] == str(k)), key=lambda r: float(r["cv_error"]))
        assert q[0]["source"] == f"F{best['subset']}_r{best['replicate']}"


def test_figures(adm):
    cfg, _p = adm
    figs = adm_dir(cfg) / "figures"
    names = ["admixture_cv_error", "admixture_cv_delta", *(f"admixture_q_K{k}" for k in (1, 2, 3))]
    for n in names:
        for ext in ("png", "csv"):
            assert (figs / f"{n}.{ext}").stat().st_size > 0, n


def test_same_seed_gives_identical_results_and_another_seed_does_not(adm, run_snakemake, synthetic, tmp_path):
    cfg, _p = adm
    again, p = fake_cfg(tmp_path / "same", synthetic)
    assert run_snakemake(p).returncode == 0
    for name in ("admixture_cv.tsv", "admixture_Q_K2.tsv"):
        assert (adm_dir(again) / name).read_bytes() == (adm_dir(cfg) / name).read_bytes(), name
    other, p = fake_cfg(tmp_path / "other", synthetic, seed=12)
    assert run_snakemake(p).returncode == 0
    assert (adm_dir(other) / "admixture_Q_K2.tsv").read_bytes() != (adm_dir(cfg) / "admixture_Q_K2.tsv").read_bytes()


def test_an_interrupted_run_is_resumed_alone(adm, run_snakemake):
    cfg, p = adm
    run = adm_dir(cfg) / "runs" / "F2" / "K3" / "r1"
    for f in run.iterdir():  # interrupted before this run finished, so before the gather step
        f.unlink()
    (adm_dir(cfg) / "admixture_cv.tsv").unlink()
    res = run_snakemake(p, "--dry-run")
    assert res.returncode == 0, res.stdout + res.stderr
    jobs = [l.split() for l in res.stdout.splitlines() if l.strip().startswith("structure_admixture_run")]
    assert jobs and jobs[0][1] == "1", res.stdout


def test_gather_requires_a_minimum_fraction_of_successful_runs(run_snakemake, synthetic, tmp_path, monkeypatch):
    monkeypatch.setenv("FAKE_ADMIXTURE_FAIL_K", "2")  # 6 of 18 runs fail
    cfg, p = fake_cfg(tmp_path / "strict", synthetic)
    res = run_snakemake(p)
    assert res.returncode != 0
    assert "12 of 18" in res.stdout + res.stderr
    cfg, p = fake_cfg(tmp_path / "lenient", synthetic, min_success_fraction=0.5)
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    rows = table(adm_dir(cfg) / "admixture_cv.tsv")
    assert sum(r["status"] == "failed" for r in rows) == 6


def test_a_failed_run_is_retried_before_being_recorded_as_failed(run_snakemake, synthetic, tmp_path, monkeypatch):
    monkeypatch.setenv("FAKE_ADMIXTURE_FAIL_K", "2")
    cfg, p = fake_cfg(tmp_path, synthetic, min_success_fraction=0.5, retries=2, subsets=1, replicates=1)
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    out = res.stdout + res.stderr
    assert out.count("Trying to restart job") == 2  # K=2 attempted 3 times, then recorded as failed
    assert table(adm_dir(cfg) / "admixture_Q_K2.tsv") == []  # no successful run for K=2


# ---- OpenADMIXTURE from bioconda when tools.admixture is not set ---------------------------
def test_without_tools_admixture_the_runs_call_openadmixture_from_the_path(run_snakemake, synthetic, tmp_path,
                                                                           monkeypatch):
    """No tools.admixture: the config is valid and each run calls `openadmixture`, which
    Snakemake's conda environment (workflow/envs/openadmixture.yaml) puts on the PATH; here
    the stand-in binary plays that part."""
    bindir = tmp_path / "bin"
    bindir.mkdir()
    (bindir / "openadmixture").symlink_to(FAKE)
    cfg, p = make_cfg(tmp_path / "run", synthetic, {**PARAMS, "subsets": 1, "replicates": 1, "k_max": 2},
                      tools={"check_timeout_s": 10})
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ['PATH']}")
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    rows = table(adm_dir(cfg) / "admixture_cv.tsv")
    assert len(rows) == 2 and all(r["status"] == "ok" for r in rows)


@pytest.mark.parametrize("declared", [False, True])
def test_the_run_environment_is_openadmixture_only_without_tools_admixture(run_snakemake, synthetic, tmp_path,
                                                                           declared):
    tools = {"admixture": str(FAKE)} if declared else {"check_timeout_s": 10}
    _cfg, p = make_cfg(tmp_path, synthetic, PARAMS, tools=tools)
    res = run_snakemake(p, "--list-conda-envs")
    assert res.returncode == 0, res.stdout + res.stderr
    assert ("envs/openadmixture.yaml" in res.stdout) is not declared, res.stdout


def test_openadmixture_environment_pins_the_bioconda_package(repo):
    env = yaml.safe_load((repo / "workflow" / "envs" / "openadmixture.yaml").read_text())
    assert "bioconda" in env["channels"]
    assert any(re.fullmatch(r"openadmixture=\d+\.\d+\.\d+", d) for d in env["dependencies"] if isinstance(d, str))
