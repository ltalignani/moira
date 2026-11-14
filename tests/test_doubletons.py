"""Doubleton sharing observed through the workflow on the synthetic dataset,
against an independent computation from the raw VCF."""
import csv
import gzip
import math
from itertools import combinations
from pathlib import Path

import numpy as np
import pytest
import yaml

GROUPS = ("popA", "popB", "popC")


def make_cfg(tmp_path, synthetic, seed=5, exclude=(), **params):
    raw = yaml.safe_load(synthetic["config"].read_text())
    raw["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    raw["analyses"] = ["doubletons"]
    raw["params"] = {"doubletons": params} if params else {}
    raw["figures"] = {"dpi": 72, "formats": ["png"]}
    raw["seed"] = seed
    tmp_path.mkdir(parents=True, exist_ok=True)
    if exclude:
        (tmp_path / "exclude.txt").write_text("".join(c + "\n" for c in exclude))
        raw["input"]["metadata"]["exclude"] = str(tmp_path / "exclude.txt")
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(raw))
    return raw, p


def out_dir(cfg):
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "diversity" / "doubletons"


def table(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


@pytest.fixture(scope="module")
def dbl(run_snakemake, synthetic, tmp_path_factory):
    # one popA sample excluded: popA has 9 samples, the others are subsampled to 9
    cfg, p = make_cfg(tmp_path_factory.mktemp("dbl"), synthetic, exclude=["S01"])
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg


def callable_positions(bed_gz):
    ok = set()
    with gzip.open(bed_gz, "rt") as fh:
        for line in fh:
            _c, a, b = line.split("\t")[:3]
            ok.update(range(int(a) + 1, int(b) + 1))
    return ok


def independent_sharing(synthetic, cfg, chosen, coverage=0.8):
    """Mean number of doubletons shared per pair of individuals, by pair of groups."""
    mask = Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "prep" / "mask" / "global"
    ok = {c: callable_positions(mask / f"{c}.callable.bed.gz") for c in ("chr1", "chr2", "chr3")}
    codes = list(chosen)
    shared = np.zeros((len(codes), len(codes)), dtype=int)
    with gzip.open(synthetic["vcf"], "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                col = {s: i for i, s in enumerate(f[9:])}
                continue
            snp = len(f[3]) == 1 and len(f[4]) == 1  # biallelic SNP
            if not snp or f[6] not in ("PASS", ".") or int(f[1]) not in ok[f[0]]:
                continue
            gts = [f[9 + col[c]].split(":")[0].replace("|", "/").split("/") for c in codes]
            called = [g for g in gts if "." not in g]
            if len(called) < math.ceil(coverage * len(codes) - 1e-9):
                continue
            alt = sum(a == "1" for g in gts for a in g)
            ref = sum(a == "0" for g in gts for a in g)
            if min(alt, ref) != 2:
                continue
            het = [i for i, g in enumerate(gts) if "." not in g and sorted(g) == ["0", "1"]]
            for i, j in combinations(het, 2):
                shared[i, j] += 1
                shared[j, i] += 1
    out = {}
    for a in GROUPS:
        for b in GROUPS:
            ia = [i for i, c in enumerate(codes) if chosen[c] == a]
            ib = [i for i, c in enumerate(codes) if chosen[c] == b]
            vals = [shared[i, j] for i, j in combinations(ia, 2)] if a == b else [shared[i, j] for i in ia for j in ib]
            out[(a, b)] = float(np.mean(vals))
    return out


def test_groups_are_subsampled_to_the_smallest_group(dbl):
    chosen = table(out_dir(dbl) / "doubletons_samples.tsv")
    counts = {g: sum(r["group"] == g for r in chosen) for g in GROUPS}
    assert counts == {"popA": 9, "popB": 9, "popC": 9}
    assert "S01" not in {r["code"] for r in chosen}


def test_sharing_matches_an_independent_computation(dbl, synthetic):
    chosen = {r["code"]: r["group"] for r in table(out_dir(dbl) / "doubletons_samples.tsv")}
    want = independent_sharing(synthetic, dbl, chosen)
    rows = table(out_dir(dbl) / "doubletons.tsv")
    assert len(rows) == 9
    for r in rows:
        assert float(r["mean_shared"]) == pytest.approx(want[(r["group1"], r["group2"])], rel=1e-9), r
    assert sum(float(r["mean_shared"]) for r in rows) > 0
    assert all(float(r["se"]) > 0 for r in rows if r["group1"] == r["group2"])


def test_recent_ancestry_is_shared_more_within_groups(dbl):
    rows = {(r["group1"], r["group2"]): float(r["mean_shared"]) for r in table(out_dir(dbl) / "doubletons.tsv")}
    for g in GROUPS:
        assert all(rows[(g, g)] > rows[(g, o)] for o in GROUPS if o != g), g


def test_subsample_follows_the_global_seed(dbl, run_snakemake, synthetic, tmp_path):
    same, p = make_cfg(tmp_path / "same", synthetic, exclude=["S01"])
    other, q = make_cfg(tmp_path / "other", synthetic, seed=6, exclude=["S01"])
    assert run_snakemake(p, str(out_dir(same) / "doubletons_samples.tsv")).returncode == 0
    assert run_snakemake(q, str(out_dir(other) / "doubletons_samples.tsv")).returncode == 0
    ref = (out_dir(dbl) / "doubletons_samples.tsv").read_text()
    assert (out_dir(same) / "doubletons_samples.tsv").read_text() == ref
    assert (out_dir(other) / "doubletons_samples.tsv").read_text() != ref


def test_heatmap_with_data_table(dbl):
    for ext in ("png", "csv"):
        assert (out_dir(dbl) / "figures" / f"doubletons_heatmap.{ext}").stat().st_size > 0


def test_small_groups_are_skipped_with_a_message(run_snakemake, synthetic, tmp_path):
    cfg, p = make_cfg(tmp_path, synthetic, exclude=["S21", "S22", "S23", "S24", "S25"])  # popC keeps 5
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "doubletons: group 'popC' has 5 samples (< 8); skipped" in res.stdout + res.stderr
    assert {r["group"] for r in table(out_dir(cfg) / "doubletons_samples.tsv")} == {"popA", "popB"}


def test_coverage_rule_is_registered(repo):
    from moira.validation import register_ids
    assert "doubleton-coverage" in register_ids(repo / "docs" / "divergences.md")


def test_coverage_threshold_counts_whole_individuals():
    from moira.doubletons import min_called
    assert min_called(0.7, 10) == 7  # 0.7 * 10 is 7.000000000000001 in floating point
    assert min_called(0.8, 9) == 8 and min_called(1.0, 9) == 9


def test_each_group_has_its_own_seed():
    from moira.doubletons import subsample
    members = {"a": [f"a{i}" for i in range(5)], "b": [f"b{i}" for i in range(10)]}  # b draws 5 of 10
    with_c = {**members, "c": [f"c{i}" for i in range(10)], "0first": [f"z{i}" for i in range(10)]}
    pick = lambda m: {c for c, g in subsample({"seed": 3}, m) if g == "b"}  # noqa: E731
    assert pick(members) == pick(with_c)  # adding groups does not change another group's draw


# ---- bootstrap over individuals --------------------------------------------------------------
def fabricated(n_per=6, value=1, hub=None):
    chosen = [(f"a{i}", "a") for i in range(n_per)] + [(f"b{i}", "b") for i in range(n_per)]
    shared = np.full((2 * n_per, 2 * n_per), value, dtype=np.int64)
    np.fill_diagonal(shared, 0)
    if hub is not None:  # all sharing carried by one individual of group a
        shared[:] = 0
        shared[hub, :] = shared[:, hub] = 30
        np.fill_diagonal(shared, 0)
    return shared, chosen


def test_identical_individuals_give_a_zero_bootstrap_error():
    from moira.doubletons import summarise
    shared, chosen = fabricated(value=4)
    for r in summarise(shared, chosen, n_bootstrap=200, seed=1):
        assert r["mean_shared"] == 4 and r["se"] == pytest.approx(0, abs=1e-12)


def test_bootstrap_over_individuals_sees_what_pairs_hide():
    from moira.doubletons import summarise
    shared, chosen = fabricated(hub=0)
    rows = {(r["group1"], r["group2"]): r for r in summarise(shared, chosen, n_bootstrap=500, seed=1)}
    within = rows[("a", "a")]
    pairs = np.array([shared[i, j] for i, j in combinations(range(6), 2)], dtype=float)
    naive = pairs.std(ddof=1) / math.sqrt(len(pairs))  # pairs treated as independent
    assert within["se"] > naive


def test_bootstrap_is_reproducible_from_the_seed():
    from moira.doubletons import summarise
    shared, chosen = fabricated(hub=2)
    a = summarise(shared, chosen, n_bootstrap=100, seed=7)
    assert a == summarise(shared, chosen, n_bootstrap=100, seed=7)
    assert a != summarise(shared, chosen, n_bootstrap=100, seed=8)
