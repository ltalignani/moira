"""GONE2 in independent-runs mode, observed through the workflow on the synthetic
dataset with a stand-in binary (tests/bin/fake_gone2) that has GONE2's command
line, output files and 20 cM chromosome minimum."""
import math

import pytest
import yaml

from gone2_support import GROUPS, SPECIES, gone2_dir
from gone2_support import make_cfg as support_cfg
from moira.gone2 import reliability, t_interval
from moira.seeds import derive_seed
from moira.tables import read_tsv

RUNS = 3


def make_cfg(tmp_path, synthetic, params=None, species=None, regions=None):
    return support_cfg(tmp_path, synthetic, {"runs": RUNS, "threads": 1, **(params or {})},
                       species={**SPECIES, **(species or {})}, regions=regions)


@pytest.fixture(scope="module")
def gone2(run_snakemake, synthetic, tmp_path_factory):
    cfg, config_path = make_cfg(tmp_path_factory.mktemp("gone2"), synthetic)
    res = run_snakemake(config_path)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg


# ---- the t-interval -----------------------------------------------------------------------------
def test_t_interval_worked_example():
    # mean 12, sd 2, n 3: half-width t(0.975, 2) * 2 / sqrt(3) = 4.302653 * 1.154701 = 4.968275
    mean, low, high = t_interval([10.0, 12.0, 14.0])
    assert mean == 12.0
    assert low == pytest.approx(7.031725, abs=1e-5)
    assert high == pytest.approx(16.968275, abs=1e-5)


def test_t_interval_of_one_value_is_undefined():
    mean, low, high = t_interval([7.0])
    assert mean == 7.0 and math.isnan(low) and math.isnan(high)


# ---- through the workflow -----------------------------------------------------------------------
def test_each_run_keeps_its_three_gone2_files_and_its_derived_seed(gone2):
    for g in GROUPS:
        for i in range(1, RUNS + 1):
            run = gone2_dir(gone2) / "runs" / g / f"r{i}"
            for suffix in ("Ne", "d2", "STATS"):
                assert (run / f"run_GONE2_{suffix}").stat().st_size > 0, (g, i, suffix)
            status = yaml.safe_load((run / "status.json").read_text())
            assert status["status"] == "ok"
            assert status["seed"] == derive_seed(gone2["seed"], "gone2", g, i)


def test_replicate_matrix_and_summary_per_group(gone2):
    for g in GROUPS:
        reps = read_tsv(gone2_dir(gone2) / f"{g}.replicates.tsv")
        summary = read_tsv(gone2_dir(gone2) / f"{g}.summary.tsv")
        assert [int(r["generation"]) for r in reps] == list(range(1, 151))  # true generation labels
        assert list(reps[0]) == ["generation", *(f"r{i}" for i in range(1, RUNS + 1))]
        for rep, s in zip(reps, summary):
            values = [float(rep[f"r{i}"]) for i in range(1, RUNS + 1)]
            assert s["generation"] == rep["generation"]
            assert int(s["n_runs"]) == RUNS
            assert float(s["ne_mean"]) == pytest.approx(sum(values) / RUNS, rel=1e-9)
            assert float(s["ne_ci_low"]) < float(s["ne_mean"]) < float(s["ne_ci_high"])
            assert float(s["years"]) == pytest.approx(int(s["generation"]) * SPECIES["generation_time"])


def test_figures_per_group_and_overlay(gone2):
    figs = gone2_dir(gone2) / "figures"
    for name in [*(f"gone2_{g}" for g in GROUPS), "gone2_overlay"]:
        for ext in ("png", "csv"):
            assert (figs / f"{name}.{ext}").stat().st_size > 0, name


def test_robustness_table_for_every_group(gone2):
    rows = read_tsv(gone2_dir(gone2) / "gone2_robustness.tsv")
    assert list(rows[0]) == ["group", "generation", "years", "n_runs", "n", "theta", "ne", "g_mean",
                             "g_ci_low", "g_ci_high", "reliability"]
    assert {r["group"] for r in rows} == set(GROUPS)
    for r in rows:
        assert 1 <= int(r["generation"]) <= 150
        assert int(r["n_runs"]) == RUNS
        assert float(r["years"]) == pytest.approx(int(r["generation"]) * SPECIES["generation_time"])
        assert r["reliability"] == reliability(float(r["g_mean"]), [10, 100])


def test_robustness_figure_per_group(gone2):
    figs = gone2_dir(gone2) / "figures"
    for g in GROUPS:
        for ext in ("png", "csv"):
            assert (figs / f"gone2_robustness_{g}.{ext}").stat().st_size > 0, g


def test_robustness_thresholds_are_checked(run_snakemake, synthetic, tmp_path):
    _cfg, config_path = make_cfg(tmp_path, synthetic, {"g_thresholds": [100, 10]})
    res = run_snakemake(config_path, "--dry-run")
    assert res.returncode != 0
    assert "params.gone2.g_thresholds" in res.stdout + res.stderr


def test_same_seed_gives_identical_results(gone2, run_snakemake, synthetic, tmp_path):
    again, config_path = make_cfg(tmp_path, synthetic)
    assert run_snakemake(config_path).returncode == 0
    for g in GROUPS:
        for name in (f"{g}.replicates.tsv", f"{g}.summary.tsv"):
            assert (gone2_dir(again) / name).read_bytes() == (gone2_dir(gone2) / name).read_bytes(), name


def test_structure_option_reads_gone2s_metapopulation_outputs(run_snakemake, synthetic, tmp_path):
    """With -x GONE2 writes _GONE2_mix_* files and an N_T column instead of Ne_diploids."""
    cfg, config_path = make_cfg(tmp_path, synthetic, params={"structure": True, "runs": 2})
    res = run_snakemake(config_path)
    assert res.returncode == 0, res.stdout + res.stderr
    run = gone2_dir(cfg) / "runs" / "popA" / "r1"
    assert all((run / f"run_GONE2_mix_{k}").exists() for k in ("Ne", "d2", "STATS"))
    assert len(read_tsv(gone2_dir(cfg) / "popA.summary.tsv")) == 150


def test_chromosomes_under_20_cm_are_left_out_with_a_message(run_snakemake, synthetic, tmp_path):
    regions = {"most": [{"chrom": "chr1", "start": 1, "end": 100_000}, {"chrom": "chr2", "start": 1, "end": 100_000},
                        {"chrom": "chr3", "start": 1, "end": 10_000}]}  # chr3: about 10 cM
    cfg, config_path = make_cfg(tmp_path, synthetic, params={"region_set": "most", "runs": 1}, regions=regions)
    res = run_snakemake(config_path)
    assert res.returncode == 0, res.stdout + res.stderr  # the stand-in, like GONE2, refuses short chromosomes
    chroms = {r["chrom"]: r for r in read_tsv(gone2_dir(cfg) / "popA.chromosomes.tsv")}
    assert chroms["chr3"]["kept"] == "False" and chroms["chr1"]["kept"] == "True"
    assert "chr3" in res.stdout + res.stderr and "20 cM" in res.stdout + res.stderr


def test_no_chromosome_long_enough_stops_with_a_message(run_snakemake, synthetic, tmp_path):
    _cfg, config_path = make_cfg(tmp_path, synthetic, species={"recombination_rate": 1e-8})
    res = run_snakemake(config_path)
    assert res.returncode != 0
    assert "no chromosome spans at least 20 cM" in res.stdout + res.stderr


def test_gather_requires_a_minimum_fraction_of_successful_runs(run_snakemake, synthetic, tmp_path, monkeypatch):
    monkeypatch.setenv("FAKE_GONE2_FAIL_IF", "/r2/")  # run 2 of every group fails
    strict, config_path = make_cfg(tmp_path / "strict", synthetic, params={"retries": 0})
    res = run_snakemake(config_path)
    assert res.returncode != 0
    assert "2 of 3" in res.stdout + res.stderr
    assert not (gone2_dir(strict) / "gone2_robustness.tsv").exists()  # G is gated by the same check
    cfg, config_path = make_cfg(tmp_path / "lenient", synthetic, params={"retries": 0, "min_success_fraction": 0.5})
    res = run_snakemake(config_path)
    assert res.returncode == 0, res.stdout + res.stderr
    reps = read_tsv(gone2_dir(cfg) / "popA.replicates.tsv")
    assert list(reps[0]) == ["generation", "r1", "r3"]


def test_the_binary_is_required(run_snakemake, synthetic, tmp_path):
    cfg, config_path = make_cfg(tmp_path, synthetic)
    cfg["tools"] = {}
    config_path.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(config_path, "--dry-run")
    assert res.returncode != 0
    assert "requires tools.gone2" in res.stdout + res.stderr
