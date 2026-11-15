"""ADMIXTURE through the workflow with a real ADMIXTURE-compatible binary
(ADMIXTURE 1.3 or OpenADMIXTURE.jl's `openadmixture`), named by the
MOIRA_ADMIXTURE environment variable; skipped when it is not set.
A Julia launcher must have been run once (`openadmixture --help`) after
each update, so the parallel jobs do not each precompile the package."""
import os
from pathlib import Path

import pytest
import yaml

from test_admixture import adm_dir, make_cfg, table

BINARY = os.environ.get("MOIRA_ADMIXTURE")
pytestmark = pytest.mark.skipif(not BINARY or not Path(BINARY).is_file(),
                                reason="MOIRA_ADMIXTURE does not name an ADMIXTURE binary")
PARAMS = {"subsets": 2, "subset_size": 300, "replicates": 2, "k_min": 1, "k_max": 3}


def run(run_snakemake, synthetic, tmp_path, seed):
    cfg, p = make_cfg(tmp_path, synthetic, seed=seed, **PARAMS)
    cfg["tools"] = {"admixture": BINARY, "check_timeout_s": 120}
    p.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg


@pytest.fixture(scope="module")
def real(run_snakemake, synthetic, tmp_path_factory):
    return run(run_snakemake, synthetic, tmp_path_factory.mktemp("real"), seed=5)


def test_every_run_succeeds_with_a_cross_validation_error(real):
    rows = table(adm_dir(real) / "admixture_cv.tsv")
    assert len(rows) == 2 * 2 * 3
    assert all(r["status"] == "ok" for r in rows), rows
    assert all(0 < float(r["cv_error"]) < 10 for r in rows)


def test_ancestry_proportions_sum_to_one(real):
    for k in (1, 2, 3):
        q = table(adm_dir(real) / f"admixture_Q_K{k}.tsv")
        assert len(q) == 30
        assert all(abs(sum(float(r[f"Q{i}"]) for i in range(1, k + 1)) - 1) < 1e-3 for r in q)


def test_same_seed_gives_identical_results(real, run_snakemake, synthetic, tmp_path):
    again = run(run_snakemake, synthetic, tmp_path, seed=5)
    names = ["admixture_cv.tsv", *(f"admixture_Q_K{k}.tsv" for k in (1, 2, 3))]
    for n in names:
        assert (adm_dir(again) / n).read_bytes() == (adm_dir(real) / n).read_bytes(), n
