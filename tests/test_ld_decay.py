"""LD decay: the window sampling and permutation baseline on fabricated
genotypes, and the analysis observed through the workflow on the synthetic dataset."""
import csv
from pathlib import Path

import numpy as np
import pytest
import yaml

from moira.ld_decay import collect_ld, pair_r2

# the synthetic chromosomes hold a few hundred common SNPs: small windows, few bins
PARAMS = {"window_sizes": [10, 20, 40], "n_reps": [200, 100, 50], "window_points": 10,
          "baseline_window": 10, "baseline_reps": 50, "n_bins": 30}


# ---- window sampling --------------------------------------------------------------------------
def test_linked_snps_give_r2_one_and_their_distances():
    pos = np.array([100, 150, 400, 1000, 5000])
    gn = np.tile(np.array([0, 1, 2, 1, 0, 2, 1, 0], dtype="i1"), (5, 1))  # identical SNPs
    # 5 SNPs and windows of 4: the only possible start is the first SNP
    dist, r2 = collect_ld(pos, gn, n_rep=1, window_size=4, window_step=1, rng=np.random.default_rng(1))
    assert sorted(dist.tolist()) == sorted([50, 300, 900, 250, 850, 600])
    assert np.allclose(r2, 1)


def test_permutation_breaks_linkage():
    rng = np.random.default_rng(3)
    base = rng.integers(0, 3, size=40).astype("i1")
    gn = np.tile(base, (11, 1))
    pos = np.arange(11) * 100 + 1
    _d, r2 = collect_ld(pos, gn, n_rep=1, window_size=10, window_step=1, rng=np.random.default_rng(1),
                        permute=True)
    assert np.nanmean(r2) < 0.5


def test_windows_follow_the_seed():
    rng = np.random.default_rng(5)
    gn = rng.integers(0, 3, size=(200, 30)).astype("i1")
    pos = np.sort(rng.choice(100_000, 200, replace=False)) + 1
    a = collect_ld(pos, gn, 20, 10, 1, np.random.default_rng(9))
    b = collect_ld(pos, gn, 20, 10, 1, np.random.default_rng(9))
    c = collect_ld(pos, gn, 20, 10, 1, np.random.default_rng(10))
    assert (a[0] == b[0]).all() and not (a[0].shape == c[0].shape and (a[0] == c[0]).all())


def test_r2_equals_rogers_huff_without_missing_data():
    import allel2
    rng = np.random.default_rng(2)
    gn = rng.integers(0, 3, size=(12, 25)).astype("i1")
    assert np.allclose(pair_r2(gn), allel2.rogers_huff_r(gn) ** 2)


def test_missing_genotypes_are_left_out_pair_by_pair():
    rng = np.random.default_rng(4)
    gn = rng.integers(0, 3, size=(3, 30)).astype("i1")
    holed = gn.copy()
    holed[0, 5] = -1
    keep = np.arange(30) != 5
    expected = np.corrcoef(gn[0, keep], gn[1, keep])[0, 1] ** 2
    r2 = pair_r2(holed)  # condensed order: (0,1), (0,2), (1,2)
    assert r2[0] == pytest.approx(expected) and r2[2] == pytest.approx(pair_r2(gn)[2])


def test_permutation_breaks_linkage_even_in_small_groups():
    rng = np.random.default_rng(6)
    base = rng.integers(0, 3, size=8).astype("i1")  # 8 individuals, the default minimum group size
    gn = np.tile(base, (31, 1))
    pos = np.arange(31) * 100 + 1
    dist, r2 = collect_ld(pos, gn, n_rep=50, window_size=30, window_step=1, rng=np.random.default_rng(1),
                          permute=True)
    # shifting row j by j individuals (legacy) left SNPs 8 ranks apart identical (r2 = 1)
    eight_apart = (dist // 100) % 8 == 0
    assert np.mean(np.isclose(r2[eight_apart], 1)) < 0.5
    assert np.nanmean(r2) == pytest.approx(1 / 7, abs=0.05)  # independent shuffles of 8 individuals


# ---- through the workflow ----------------------------------------------------------------------
def make_cfg(tmp_path, synthetic, seed=3, exclude=(), **extra):
    raw = yaml.safe_load(synthetic["config"].read_text())
    raw["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    raw["analyses"] = ["ld_decay"]
    raw["params"] = {"ld_decay": {**PARAMS, **extra}}
    raw["figures"] = {"dpi": 72, "formats": ["png"]}
    raw["seed"] = seed
    tmp_path.mkdir(parents=True, exist_ok=True)
    if exclude:
        (tmp_path / "exclude.txt").write_text("".join(c + "\n" for c in exclude))
        raw["input"]["metadata"]["exclude"] = str(tmp_path / "exclude.txt")
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(raw))
    return raw, p


def ld_dir(cfg):
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "diversity" / "ld_decay"


def table(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


@pytest.fixture(scope="module")
def ld(run_snakemake, synthetic, tmp_path_factory):
    cfg, p = make_cfg(tmp_path_factory.mktemp("ld"), synthetic)
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg


def test_curve_table_per_group_and_chromosome(ld):
    rows = table(ld_dir(ld) / "ld_decay.tsv")
    assert {(r["group"], r["chrom"]) for r in rows} == {(g, c) for g in ("popA", "popB", "popC")
                                                        for c in ("chr1", "chr2", "chr3")}
    assert {"distance", "r2", "baseline", "ld"} <= set(rows[0])
    for r in rows:
        if r["r2"]:
            # values are written with 10 significant digits
            assert float(r["ld"]) == pytest.approx(float(r["r2"]) - float(r["baseline"]), rel=1e-8, abs=1e-9)
    assert sum(1 for r in rows if r["group"] == "popA" and r["chrom"] == "chr1") <= PARAMS["n_bins"] - 1


def test_linkage_decays_with_distance(ld):
    rows = [r for r in table(ld_dir(ld) / "ld_decay.tsv") if r["ld"]]
    d = np.array([float(r["distance"]) for r in rows])
    y = np.array([float(r["ld"]) for r in rows])
    short, far = y[d < np.quantile(d, 0.25)], y[d > np.quantile(d, 0.75)]
    assert short.mean() > far.mean()


def test_same_seed_same_curves_other_seed_other_curves(ld, run_snakemake, synthetic, tmp_path):
    same, p = make_cfg(tmp_path / "same", synthetic)
    other, q = make_cfg(tmp_path / "other", synthetic, seed=4)
    assert run_snakemake(p, str(ld_dir(same) / "ld_decay.tsv")).returncode == 0
    assert run_snakemake(q, str(ld_dir(other) / "ld_decay.tsv")).returncode == 0
    ref = (ld_dir(ld) / "ld_decay.tsv").read_bytes()
    assert (ld_dir(same) / "ld_decay.tsv").read_bytes() == ref
    assert (ld_dir(other) / "ld_decay.tsv").read_bytes() != ref


def test_one_figure_per_group(ld):
    for g in ("popA", "popB", "popC"):
        for ext in ("png", "csv"):
            assert (ld_dir(ld) / "figures" / f"ld_decay_{g}.{ext}").stat().st_size > 0


def test_small_groups_are_skipped_with_a_message(run_snakemake, synthetic, tmp_path):
    cfg, p = make_cfg(tmp_path, synthetic, exclude=["S21", "S22", "S23", "S24", "S25"])
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "ld_decay: group 'popC' has 5 samples (< 8); skipped" in res.stdout + res.stderr
    assert {r["group"] for r in table(ld_dir(cfg) / "ld_decay.tsv")} == {"popA", "popB"}


def test_mask_can_be_switched_off(run_snakemake, synthetic, tmp_path):
    _cfg, p = make_cfg(tmp_path, synthetic, use_mask=False)
    res = run_snakemake(p, "--dry-run")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "prep_mask" not in res.stdout + res.stderr  # no callable mask is built for this analysis
