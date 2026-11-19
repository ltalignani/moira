"""Inversion karyotyping (optional module `karyotyping`) through the workflow on
the synthetic dataset. It simulates no inversion, so these tests check the
contract (one row per sample and inversion, three classes ordered on PC1, the
figures, no inversion = nothing done); the classification itself is tested on
fabricated PC1 values in test_karyotyping.py."""
import csv
from pathlib import Path

import pytest
import yaml

from moira.tables import read_tsv

INVERSIONS = [{"name": "inv1", "chrom": "chr1", "start": 1, "end": 60_000},
              {"name": "2La", "chrom": "chr2", "start": 20_000, "end": 90_000}]


def make_cfg(tmp_path, synthetic, inversions=INVERSIONS, **extra):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ["karyotyping"]
    cfg["filters"] = {"pca": {"ld": None}}  # the synthetic genome is too small for LD pruning
    cfg["figures"] = {"dpi": 72}
    cfg["inversions"] = inversions
    cfg.update(extra)
    tmp_path.mkdir(parents=True, exist_ok=True)
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return cfg, p


def out_dir(cfg):
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "structure" / "karyotyping"


@pytest.fixture(scope="module")
def karyotyped(run_snakemake, synthetic, tmp_path_factory):
    cfg, p = make_cfg(tmp_path_factory.mktemp("karyotyping"), synthetic)
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg


def test_the_karyotype_table_has_one_row_per_sample_and_inversion(karyotyped):
    rows = read_tsv(out_dir(karyotyped) / "karyotypes.tsv")
    assert list(rows[0]) == ["inversion", "code", "group", "PC1", "PC2", "class", "karyotype"]
    assert [r["inversion"] for r in rows] == ["inv1"] * 30 + ["2La"] * 30
    codes = [r["code"] for r in rows if r["inversion"] == "inv1"]
    assert len(set(codes)) == 30 and codes == [r["code"] for r in rows if r["inversion"] == "2La"]
    assert {r["group"] for r in rows} == {"popA", "popB", "popC"}


def test_each_inversion_has_three_classes_ordered_on_pc1(karyotyped):
    rows = read_tsv(out_dir(karyotyped) / "karyotypes.tsv")
    labels = {"0": "homozygous_low_PC1", "1": "heterozygous", "2": "homozygous_high_PC1"}
    for inv in ("inv1", "2La"):
        sub = [r for r in rows if r["inversion"] == inv]
        assert {r["class"] for r in sub} == {"0", "1", "2"}, inv
        assert all(r["karyotype"] == labels[r["class"]] for r in sub)
        pc1 = {c: [float(r["PC1"]) for r in sub if r["class"] == c] for c in "012"}
        assert max(pc1["0"]) < min(pc1["1"]) and max(pc1["1"]) < min(pc1["2"]), inv
    # one PCA per region: the two inversions do not give the same axis
    assert ([r["PC1"] for r in rows if r["inversion"] == "inv1"]
            != [r["PC1"] for r in rows if r["inversion"] == "2La"])


def test_each_inversion_has_its_pc1_pc2_and_pc1_histogram_figures(karyotyped):
    figs = out_dir(karyotyped) / "figures"
    for inv in ("inv1", "2La"):
        for what in ("pc1_pc2", "pc1_histogram"):
            for ext in ("png", "pdf", "csv"):
                assert (figs / f"karyotyping_{what}_{inv}.{ext}").stat().st_size > 0, (inv, what, ext)
        with open(figs / f"karyotyping_pc1_histogram_{inv}.csv", newline="") as fh:
            histogram = list(csv.DictReader(fh))
        assert {r["class"] for r in histogram} == {"0", "1", "2"}


def test_without_inversions_karyotyping_does_nothing_and_raises_no_error(run_snakemake, synthetic, tmp_path):
    _cfg, p = make_cfg(tmp_path, synthetic, inversions=[])
    res = run_snakemake(p, "--dry-run")
    out = res.stdout + res.stderr
    assert res.returncode == 0, out
    assert "no inversion declared" in out
    assert "structure_karyotyping" not in out


def test_an_inversion_name_unfit_for_file_names_is_refused(run_snakemake, synthetic, tmp_path):
    _cfg, p = make_cfg(tmp_path, synthetic, inversions=[{"name": "inv 1", "chrom": "chr1", "start": 1,
                                                         "end": 50_000}])
    res = run_snakemake(p, "--dry-run")
    assert res.returncode != 0
    assert "inversions: name 'inv 1'" in res.stdout + res.stderr
