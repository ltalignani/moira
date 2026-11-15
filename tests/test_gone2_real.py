"""GONE2 through the workflow with the real binary, named by the MOIRA_GONE2
environment variable (a path or a command on the PATH); skipped otherwise.
GONE2 needs chromosomes of at least 20 cM, so this test simulates its own
dataset: 300 kb chromosomes at 1e-6 recombination per base (30 cM each)."""
import os
import shutil

import pytest
import yaml

from gone2_support import GROUPS, gone2_dir, make_cfg
from moira.tables import read_tsv

BINARY = shutil.which(os.environ.get("MOIRA_GONE2", ""))
pytestmark = pytest.mark.skipif(BINARY is None, reason="MOIRA_GONE2 does not name an executable GONE2 binary")
RUNS = 2
STATS_N = "# Effective Number of individuals for correlations (corrected for missing genotypes):"


@pytest.fixture(scope="module")
def dataset(tmp_path_factory):
    from moira.synthetic import generate
    return generate(tmp_path_factory.mktemp("gone2_data"), seed=7, chrom_length=300_000, recombination_rate=1e-6)


def run_workflow(run_snakemake, dataset, tmp_path):
    cfg, config_path = make_cfg(tmp_path, dataset, {"uncertainty": "runs", "runs": RUNS, "threads": 2}, binary=BINARY)
    res = run_snakemake(config_path)
    assert res.returncode == 0, res.stdout + res.stderr
    return gone2_dir(cfg)


@pytest.fixture(scope="module")
def real(run_snakemake, dataset, tmp_path_factory):
    return run_workflow(run_snakemake, dataset, tmp_path_factory.mktemp("gone2_real"))


def test_every_run_writes_gone2s_three_files(real):
    for g in GROUPS:
        for i in range(1, RUNS + 1):
            run = real / "runs" / g / f"r{i}"
            assert yaml.safe_load((run / "status.json").read_text())["status"] == "ok", (g, i)
            for suffix in ("Ne", "d2", "STATS"):
                assert (run / f"run_GONE2_{suffix}").stat().st_size > 0, (g, i, suffix)
            assert STATS_N in (run / "run_GONE2_STATS").read_text()  # read by the robustness statistic (#29)


def test_summary_covers_gone2s_150_generations(real):
    for g in GROUPS:
        summary = read_tsv(real / f"{g}.summary.tsv")
        assert [int(r["generation"]) for r in summary] == list(range(1, 151))
        assert all(float(r["ne"]) > 0 and int(r["n_runs"]) == RUNS for r in summary)


def test_same_seed_gives_identical_results(real, run_snakemake, dataset, tmp_path):
    """GONE2 is deterministic for a given seed and thread count."""
    again = run_workflow(run_snakemake, dataset, tmp_path)
    for g in GROUPS:
        assert (again / f"{g}.replicates.tsv").read_bytes() == (real / f"{g}.replicates.tsv").read_bytes(), g


def test_robustness_statistic_from_real_gone2_files(real):
    """The real _d2 and _STATS files feed G: a sparse curve of 10 to 20 points (some
    margin above, the bin count depends on the data) within GONE2's generations."""
    rows = read_tsv(real / "gone2_robustness.tsv")
    for g in GROUPS:
        mine = [r for r in rows if r["group"] == g]
        assert 10 <= len(mine) <= 25, (g, len(mine))
        assert all(float(r["g"]) > 0 and float(r["n"]) > 0 for r in mine)


def test_block_bootstrap_with_real_gone2(run_snakemake, dataset, tmp_path):
    """GONE2 accepts the replicates' renumbered blocks. GONE2 is told 1e-5 per base
    (simulating at that rate is slow; only acceptance is checked here): 300 kb
    chromosomes span 300 cM, 12 blocks of 25 kb (25 cM) each, 36 in all."""
    cfg, config_path = make_cfg(tmp_path, dataset,
                                {"bootstrap_replicates": 2, "point_runs": 2, "block_size": 25_000, "threads": 2},
                                binary=BINARY, species={"recombination_rate": 1e-5})
    res = run_snakemake(config_path)
    assert res.returncode == 0, res.stdout + res.stderr
    out = gone2_dir(cfg)
    for g in GROUPS:
        for i in (1, 2):
            assert yaml.safe_load((out / "runs" / g / f"b{i}" / "status.json").read_text())["status"] == "ok", (g, i)
        summary = read_tsv(out / f"{g}.summary.tsv")
        assert [int(r["generation"]) for r in summary] == list(range(1, 151))
        assert all(float(r["ne_low"]) <= float(r["ne_high"]) for r in summary)
