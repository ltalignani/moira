"""The optional pong module observed through the workflow, with the stand-in
ADMIXTURE binary; `pong` comes first on the PATH from tests/.data/pong."""
import os

import pytest

from admixture_support import adm_dir, make_cfg, n_runs, pong_bin_dir, table

PARAMS = {"subsets": 2, "subset_size": 200, "replicates": 2, "k_min": 1, "k_max": 3}


@pytest.fixture(scope="module")
def with_pong(run_snakemake, synthetic, tmp_path_factory):
    cfg, config_path = make_cfg(tmp_path_factory.mktemp("pong"), synthetic, {**PARAMS, "pong": True})
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("PATH", f"{pong_bin_dir()}{os.pathsep}{os.environ['PATH']}")
        res = run_snakemake(config_path)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg


def test_pong_is_off_by_default(run_snakemake, synthetic, tmp_path):
    _cfg, config_path = make_cfg(tmp_path, synthetic, PARAMS)
    res = run_snakemake(config_path, "--dry-run")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "structure_admixture_gather" in res.stdout
    assert "structure_admixture_pong" not in res.stdout


def test_pong_must_be_a_boolean(run_snakemake, synthetic, tmp_path):
    _cfg, config_path = make_cfg(tmp_path, synthetic, {**PARAMS, "pong": "yes"})
    res = run_snakemake(config_path, "--dry-run")
    assert res.returncode != 0
    assert "params.admixture.pong must be true or false" in res.stdout + res.stderr


def test_pong_aligns_every_successful_run(with_pong):
    inputs = adm_dir(with_pong) / "pong" / "inputs"
    assert len((inputs / "filemap.txt").read_text().splitlines()) == n_runs(PARAMS)
    assert len((inputs / "ind2pop.txt").read_text().splitlines()) == 30  # synthetic samples
    assert (adm_dir(with_pong) / "pong" / "output" / "best_alignment_per_K.txt").stat().st_size > 0


def test_each_k_has_its_clusters_on_distinct_colour_slots(with_pong):
    rows = table(adm_dir(with_pong) / "admixture_pong_alignment.tsv")
    k_max = PARAMS["k_max"]
    for k in range(PARAMS["k_min"], k_max + 1):
        at_k = [r for r in rows if int(r["K"]) == k]
        q = table(adm_dir(with_pong) / f"admixture_Q_K{k}.tsv")
        assert {r["run"] for r in at_k} == {f"K{k}_{q[0]['source']}"}  # Moira's best replicate (F<s>_r<r>)
        assert sorted(r["cluster"] for r in at_k) == [f"Q{i}" for i in range(1, k + 1)]
        slots = [int(r["slot"]) for r in at_k]
        assert len(set(slots)) == k and all(1 <= s <= k_max for s in slots)
    assert {int(r["slot"]) for r in rows if int(r["K"]) == k_max} == set(range(1, k_max + 1))


def test_aligned_figure(with_pong):
    figs = adm_dir(with_pong) / "figures"
    for ext in ("png", "csv"):
        assert (figs / f"admixture_q_aligned.{ext}").stat().st_size > 0
