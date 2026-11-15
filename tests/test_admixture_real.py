"""ADMIXTURE through the workflow with a real ADMIXTURE-compatible binary
(ADMIXTURE 1.3 or OpenADMIXTURE.jl's `openadmixture`), named by the
MOIRA_ADMIXTURE environment variable (a path or a command on the PATH);
skipped when it is unset or does not resolve to an executable."""
import os
import shutil
from collections import Counter

import pytest

from admixture_support import adm_dir, make_cfg, n_runs, table

BINARY = shutil.which(os.environ.get("MOIRA_ADMIXTURE", ""))
pytestmark = pytest.mark.skipif(BINARY is None,
                                reason="MOIRA_ADMIXTURE does not name an executable ADMIXTURE binary")
PARAMS = {"subsets": 2, "subset_size": 300, "replicates": 2, "k_min": 1, "k_max": 3}
K_GROUPS = 3  # the synthetic dataset has 3 population groups
SEED = 5


def run_workflow(run_snakemake, synthetic, tmp_path):
    tools = {"admixture": BINARY, "check_timeout_s": 120}  # Julia start-up is slow
    cfg, config_path = make_cfg(tmp_path, synthetic, PARAMS, seed=SEED, tools=tools)
    res = run_snakemake(config_path)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg


@pytest.fixture(scope="module")
def real(run_snakemake, synthetic, tmp_path_factory):
    return run_workflow(run_snakemake, synthetic, tmp_path_factory.mktemp("real"))


def test_every_run_succeeds_with_a_cross_validation_error(real):
    rows = table(adm_dir(real) / "admixture_cv.tsv")
    assert len(rows) == n_runs(PARAMS)
    assert all(r["status"] == "ok" for r in rows), rows
    assert all(float(r["cv_error"]) > 0 for r in rows)


def test_at_k_equal_to_the_number_of_groups_each_group_gets_its_own_cluster(real):
    """Each sample's main cluster; the majority cluster of every group must be distinct."""
    q = table(adm_dir(real) / f"admixture_Q_K{K_GROUPS}.tsv")
    clusters = [f"Q{i}" for i in range(1, K_GROUPS + 1)]
    main = {}
    for r in q:
        main.setdefault(r["group"], []).append(max(clusters, key=lambda c: float(r[c])))
    assert len(main) == K_GROUPS
    majority = {g: Counter(cs).most_common(1)[0][0] for g, cs in main.items()}
    assert len(set(majority.values())) == K_GROUPS, majority


def test_same_seed_gives_identical_results(real, run_snakemake, synthetic, tmp_path):
    """Byte equality holds for openADMIXTURE and ADMIXTURE 1.3, both seeded by -s,
    even multithreaded."""
    again = run_workflow(run_snakemake, synthetic, tmp_path)
    names = ["admixture_cv.tsv", *(f"admixture_Q_K{k}.tsv" for k in range(PARAMS["k_min"], PARAMS["k_max"] + 1))]
    for name in names:
        assert (adm_dir(again) / name).read_bytes() == (adm_dir(real) / name).read_bytes(), name
