"""Panmixia test through the workflow on the synthetic dataset. Groups: popA's
ten individuals split at random into two halves (one panmictic population),
popB and popC (structured, as simulated)."""
import csv
from pathlib import Path

import pytest
import yaml

from moira.tables import read_tsv

PERMUTATIONS = 200
GROUPS = ("half1", "half2", "popB", "popC")
CHROMOSOMES = {"half1": 10, "half2": 10, "popB": 20, "popC": 20}  # 5, 5, 10, 10 diploids
PAIRS = [f"{a}_vs_{b}" for i, a in enumerate(GROUPS) for b in GROUPS[i + 1:]]


def split_metadata(src: Path, dest: Path) -> None:
    """Copy of the metadata table with a `pgroup` column: popA alternately into
    half1 and half2, the other samples in their population."""
    with open(src, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    k = 0
    for r in rows:
        if r["population"] == "popA":
            r["pgroup"] = "half1" if k % 2 == 0 else "half2"
            k += 1
        else:
            r["pgroup"] = r["population"]
    with open(dest, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[*rows[0]], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def make_cfg(tmp_path, dataset, params=None):
    tmp_path.mkdir(parents=True, exist_ok=True)
    meta = tmp_path / "samples.meta.txt"
    split_metadata(dataset["metadata"], meta)
    cfg = yaml.safe_load(dataset["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["input"]["metadata"] = {"table": str(meta), "grouping_column": "pgroup"}
    cfg["min_group_size"] = 5
    cfg["analyses"] = ["panmixia"]
    cfg["params"] = {"panmixia": {"permutations": PERMUTATIONS, "permutations_per_job": 50,
                                  "block_size": 20_000, "bootstrap_replicates": 50, **(params or {})}}
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    cfg["dashboard"] = False
    path = tmp_path / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return cfg, path


def out_dir(cfg) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "demography" / "panmixia"


def run(run_snakemake, dataset, tmp_path, *targets, **kw):
    cfg, path = make_cfg(tmp_path, dataset, **kw)
    res = run_snakemake(path, *(str(out_dir(cfg) / t) for t in targets))
    assert res.returncode == 0, res.stdout + res.stderr
    return out_dir(cfg)


@pytest.fixture(scope="module")
def full(run_snakemake, synthetic, tmp_path_factory):
    out = run(run_snakemake, synthetic, tmp_path_factory.mktemp("panmixia"))
    return out, {r["contrast"]: r for r in read_tsv(out / "panmixia.tsv")}


def test_every_pair_of_groups_is_tested_once(full):
    _, summary = full
    assert sorted(summary) == PAIRS
    for pair, r in summary.items():
        a, b = pair.split("_vs_")
        assert int(r["permutations"]) == PERMUTATIONS
        assert 2 <= int(r["n_a"]) <= CHROMOSOMES[a] and 2 <= int(r["n_b"]) <= CHROMOSOMES[b]
        assert float(r["sites"]) > 0
        assert 0 < float(r["chi2_low"]) <= float(r["chi2_high"])


def test_a_panmictic_population_split_in_two_does_not_reject_panmixia(full):
    _, summary = full
    assert float(summary["half1_vs_half2"]["p_value"]) > 0.05


def test_structured_groups_reject_panmixia(full):
    _, summary = full
    for pair in ("popB_vs_popC", "half1_vs_popB", "half2_vs_popC"):
        assert float(summary[pair]["p_value"]) < 0.05, pair
        assert float(summary[pair]["chi2"]) > float(summary[pair]["null_mean"])


def test_null_distribution_and_spectrum_tables(full):
    out, summary = full
    for pair in PAIRS:
        null = read_tsv(out / f"{pair}.null.tsv")
        assert [int(r["permutation"]) for r in null] == list(range(1, PERMUTATIONS + 1))
        assert len({r["chi2"] for r in null}) > 1  # the permutations differ (a valid null has a spread)
        cells = read_tsv(out / f"{pair}.spectrum.tsv")
        n_a, n_b = int(summary[pair]["n_a"]), int(summary[pair]["n_b"])
        assert all(2 * (int(c["i"]) + int(c["j"])) <= n_a + n_b for c in cells)  # folded
        assert sum(float(c["observed"]) for c in cells) <= float(summary[pair]["sites"]) + 1e-6


def test_figures_are_drawn(full):
    out, _ = full
    for pair in PAIRS:
        for what in ("null", "comparison", "residuals"):
            assert (out / "figures" / f"panmixia_{what}_{pair}.png").stat().st_size > 0, (what, pair)


def test_same_seed_gives_identical_results(full, run_snakemake, synthetic, tmp_path):
    out, _ = full
    files = ("pairs/popB_vs_popC.observed.tsv", "pairs/popB_vs_popC.null2.tsv")
    again = run(run_snakemake, synthetic, tmp_path, *files)
    for f in files:
        assert (again / f).read_bytes() == (out / f).read_bytes(), f


def test_fixed_projection(run_snakemake, synthetic, tmp_path):
    out = run(run_snakemake, synthetic, tmp_path, "pairs/popB_vs_popC.observed.tsv",
              params={"projection": {"popB": 8, "popC": 12}})
    row = read_tsv(out / "pairs" / "popB_vs_popC.observed.tsv")[0]
    assert (row["n_a"], row["n_b"]) == ("8", "12")
