"""Local PCA (lostruct): outlier-region logic tested on fabricated windows, and
the analysis observed through the workflow on the synthetic dataset."""
import csv
import subprocess
from pathlib import Path

import pytest
import yaml

from moira.localpca import outlier_regions

# lostruct is installed once per machine here, so test runs do not download it again
R_LIBRARY = Path(__file__).resolve().parent / ".data" / "R"


def win(chrom, i, start, end, corner):
    return {"chrom": chrom, "window": i, "start": start, "end": end, "corner": corner}


# ---- outlier regions -------------------------------------------------------------------
def test_consecutive_windows_of_one_corner_form_one_region():
    rows = [win("c1", 1, 1, 100, ""), win("c1", 2, 101, 200, "1"), win("c1", 3, 201, 300, "1"),
            win("c1", 4, 301, 400, "2"), win("c1", 5, 401, 500, "1"), win("c2", 1, 1, 90, "1")]
    assert outlier_regions(rows) == [
        {"chrom": "c1", "corner": "1", "start": 101, "end": 300, "n_windows": 2},
        {"chrom": "c1", "corner": "2", "start": 301, "end": 400, "n_windows": 1},
        {"chrom": "c1", "corner": "1", "start": 401, "end": 500, "n_windows": 1},
        {"chrom": "c2", "corner": "1", "start": 1, "end": 90, "n_windows": 1},
    ]


def test_no_corner_means_no_region():
    assert outlier_regions([win("c1", 1, 1, 100, ""), win("c1", 2, 101, 200, "")]) == []


def test_a_gap_in_window_numbers_splits_a_region():
    rows = [win("c1", 1, 1, 100, "3"), win("c1", 3, 201, 300, "3")]  # window 2 dropped (no data)
    assert [r["n_windows"] for r in outlier_regions(rows)] == [1, 1]


# ---- through the workflow -------------------------------------------------------------
WINDOW = 50


def make_cfg(tmp_path, synthetic):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ["localpca"]
    cfg["params"] = {"localpca": {"window_snps": WINDOW, "r_library": str(R_LIBRARY)}}
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return cfg, p


def table(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


@pytest.fixture(scope="module")
def lpca(run_snakemake, synthetic, tmp_path_factory):
    tmp = tmp_path_factory.mktemp("localpca")
    cfg, p = make_cfg(tmp, synthetic)
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg, p, Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "structure" / "localpca"


def n_variants(cfg, chrom):
    bcf = Path(cfg["paths"]["scratch"]) / cfg["dataset"]["name"] / "stages" / "profile" / "localpca" / f"{chrom}.bcf"
    out = subprocess.run(["bcftools", "index", "-n", str(bcf)], capture_output=True, text=True, check=True)
    return int(out.stdout.strip())


def test_mds_table_has_one_row_per_usable_window_and_ten_axes(lpca):
    cfg, _p, d = lpca
    rows = table(d / "localpca_mds.tsv")
    for chrom in ("chr1", "chr2", "chr3"):
        mine = [r for r in rows if r["chrom"] == chrom]
        full = n_variants(cfg, chrom) // WINDOW  # the incomplete last window is dropped
        numbers = [int(r["window"]) for r in mine]
        # windows whose covariance cannot be computed may be dropped, never invented
        assert len(set(numbers)) == len(numbers) and set(numbers) <= set(range(1, full + 1)), chrom
        assert len(mine) >= 0.9 * full, chrom
        starts = [int(r["start"]) for r in mine]
        assert starts == sorted(starts) and all(int(r["end"]) >= int(r["start"]) for r in mine)
    assert {f"MDS{i}" for i in range(1, 11)} <= set(rows[0]) and "MDS11" not in rows[0]


def test_outlier_windows_and_regions_are_found_without_thresholds(lpca):
    _cfg, _p, d = lpca
    rows = table(d / "localpca_mds.tsv")
    for chrom in ("chr1", "chr2", "chr3"):
        mine = [r for r in rows if r["chrom"] == chrom]
        corners = {r["corner"] for r in mine if r["corner"]}
        assert corners == {"1", "2", "3"}, chrom  # three corners of the MDS1-MDS2 cloud
        assert 0 < sum(1 for r in mine if r["corner"]) < len(mine)
    regions = table(d / "localpca_outlier_regions.tsv")
    assert regions and {"chrom", "corner", "start", "end", "n_windows"} <= set(regions[0])
    assert sum(int(r["n_windows"]) for r in regions) == sum(1 for r in rows if r["corner"])


def test_figures_are_drawn_per_chromosome(lpca):
    _cfg, _p, d = lpca
    for chrom in ("chr1", "chr2", "chr3"):
        for what in ("along_genome_MDS1", "along_genome_MDS2", "scatter"):
            for ext in ("png", "csv"):
                assert (d / "figures" / f"localpca_{what}_{chrom}.{ext}").stat().st_size > 0


def test_gathered_table_keeps_every_axis_when_chromosomes_differ(tmp_path):
    from moira.localpca import gather
    from moira.plots.localpca import plot
    a = tmp_path / "a.tsv"
    a.write_text("chrom\twindow\tstart\tend\tn_snps\tMDS1\tMDS2\tMDS3\tcorner\n"
                 "c1\t1\t1\t10\t5\t0.1\t0.2\t0.3\t1\nc1\t2\t11\t20\t5\t-0.1\t0.0\t0.1\t\n"
                 "c1\t3\t21\t30\t5\t0.0\t-0.2\t0.0\t2\n")
    b = tmp_path / "b.tsv"  # a short chromosome: two windows, a single MDS axis
    b.write_text("chrom\twindow\tstart\tend\tn_snps\tMDS1\tcorner\nc2\t1\t1\t10\t5\t0.5\t\nc2\t2\t11\t20\t5\t-0.5\t\n")
    gather([b, a], tmp_path / "mds.tsv", tmp_path / "regions.tsv")
    rows = table(tmp_path / "mds.tsv")
    assert {"MDS1", "MDS2", "MDS3"} <= set(rows[0]) and len(rows) == 5
    plot({"figures": {"dpi": 72, "formats": ["png"]}}, tmp_path / "mds.tsv", tmp_path / "fig", ["c1", "c2"])
    assert (tmp_path / "fig" / "localpca_scatter_c2.png").exists()  # drawn as "too few windows"


def test_rerun_does_not_reinstall_lostruct(lpca, run_snakemake):
    _cfg, p, _d = lpca
    res = run_snakemake(p, "--forcerun", "structure_localpca_run")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "structure_localpca_install" not in res.stdout + res.stderr
    assert "structure_localpca_run" in res.stdout + res.stderr
