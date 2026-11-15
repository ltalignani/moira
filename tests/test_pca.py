"""PCA observed through the workflow on the synthetic dataset."""
import csv
from pathlib import Path

import numpy as np
import pytest
import yaml


def pca_dir(cfg):
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "structure" / "pca"


def make_cfg(tmp_path, synthetic, **extra):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ["pca"]
    cfg["filters"] = {"pca": {"ld": None}}  # the synthetic genome is too small for LD pruning to leave many sites
    cfg["figures"] = {"dpi": 100}
    cfg.update(extra)
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return cfg, p


def table(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


@pytest.fixture(scope="module")
def pca_run(run_snakemake, synthetic, tmp_path_factory):
    tmp = tmp_path_factory.mktemp("pca")
    cfg, p = make_cfg(tmp, synthetic)
    res = run_snakemake(p)  # default target: everything enabled
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg


def test_outputs_with_data_tables(pca_run):
    d = pca_dir(pca_run)
    coords = table(d / "pca_coords.tsv")
    assert len(coords) == 30
    assert {"code", "group", "PC1", "PC10"} <= set(coords[0])
    var = table(d / "pca_variance.tsv")
    assert len(var) == 10
    ratios = [float(r["explained_variance_ratio"]) for r in var]
    assert ratios == sorted(ratios, reverse=True) and 0 < sum(ratios) <= 1
    loadings = table(d / "pca_loadings.tsv")
    assert {"chrom", "pos", "PC1"} <= set(loadings[0])
    figs = d / "figures"
    for name in ("pca_scree", "pca_pc1_pc2", "pca_pc3_pc4"):
        for ext in ("png", "pdf", "csv"):
            assert (figs / f"{name}.{ext}").stat().st_size > 0, f"{name}.{ext}"


def test_planted_group_structure_is_visible_on_the_first_axes(pca_run):
    coords = table(pca_dir(pca_run) / "pca_coords.tsv")
    xy = np.array([[float(r["PC1"]), float(r["PC2"])] for r in coords])
    groups = np.array([r["group"] for r in coords])
    centroids = {g: xy[groups == g].mean(axis=0) for g in set(groups)}
    pred = [min(centroids, key=lambda g: np.linalg.norm(p - centroids[g])) for p in xy]
    assert (np.array(pred) == groups).all()  # every sample is closest to its own group centroid


def test_same_input_gives_identical_results(run_snakemake, synthetic, pca_run, tmp_path):
    cfg, p = make_cfg(tmp_path, synthetic)
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    for name in ("pca_coords.tsv", "pca_loadings.tsv", "pca_variance.tsv"):
        assert (pca_dir(cfg) / name).read_bytes() == (pca_dir(pca_run) / name).read_bytes(), name


def test_only_autosomes_by_default(run_snakemake, synthetic, tmp_path):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["genome"]["chromosomes"]["chr3"] = {"type": "X"}
    cfg2, p = make_cfg(tmp_path, synthetic, genome=cfg["genome"])
    res = run_snakemake(p, str(pca_dir(cfg2) / "pca_loadings.tsv"))
    assert res.returncode == 0, res.stdout + res.stderr
    assert {r["chrom"] for r in table(pca_dir(cfg2) / "pca_loadings.tsv")} == {"chr1", "chr2"}


def test_chromosomes_are_configurable(run_snakemake, synthetic, tmp_path):
    cfg, p = make_cfg(tmp_path, synthetic, params={"pca": {"chromosomes": ["chr2"]}})
    res = run_snakemake(p, str(pca_dir(cfg) / "pca_loadings.tsv"))
    assert res.returncode == 0, res.stdout + res.stderr
    assert {r["chrom"] for r in table(pca_dir(cfg) / "pca_loadings.tsv")} == {"chr2"}


def test_region_set_restricts_the_variants(run_snakemake, synthetic, tmp_path):
    regions = {"win": [{"chrom": "chr1", "start": 1, "end": 50000}]}
    cfg, p = make_cfg(tmp_path, synthetic, regions=regions, params={"pca": {"region_set": "win"}})
    res = run_snakemake(p, str(pca_dir(cfg) / "pca_loadings.tsv"))
    assert res.returncode == 0, res.stdout + res.stderr
    rows = table(pca_dir(cfg) / "pca_loadings.tsv")
    assert rows and all(r["chrom"] == "chr1" and 1 <= int(r["pos"]) <= 50000 for r in rows)


def test_unknown_region_set_fails_early(run_snakemake, synthetic, tmp_path):
    _cfg, p = make_cfg(tmp_path, synthetic, params={"pca": {"region_set": "nope"}})
    res = run_snakemake(p, "-n")
    assert res.returncode != 0 and "nope" in res.stdout + res.stderr


def test_shape_by_column_changes_markers_not_colours(run_snakemake, synthetic, tmp_path):
    cfg, p = make_cfg(tmp_path, synthetic)
    cfg["figures"]["shape_by"] = "sex"
    p.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(p, str(pca_dir(cfg) / "figures" / "pca_pc1_pc2.csv"))
    assert res.returncode == 0, res.stdout + res.stderr
    rows = list(csv.DictReader((pca_dir(cfg) / "figures" / "pca_pc1_pc2.csv").read_text().splitlines()))
    assert {r["marker"] for r in rows} == {"o", "s"}  # two sexes -> two markers
    assert len({r["color"] for r in rows}) == 3       # three groups -> three colours
