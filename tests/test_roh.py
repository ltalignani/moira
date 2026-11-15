"""Runs of homozygosity and weighted FROH observed through the workflow, on a
copy of the synthetic dataset where one sample carries a planted homozygous
segment."""
import csv
import gzip
import subprocess
from pathlib import Path

import pytest
import yaml

PLANT = ("S05", "chr1", 30_001, 70_000)  # sample, chromosome, start, end (1-based, inclusive)
# The synthetic samples are outbred with ~1e-3 heterozygosity per base: the HMM is given a
# clearly lower in-ROH heterozygosity and a minimum length that fits 100 kb chromosomes.
PARAMS = {"phet_roh": 1e-5, "phet_nonroh": [0.0005, 0.001, 0.003], "transition": 1e-6, "min_roh": 25_000}


@pytest.fixture(scope="module")
def planted(synthetic, tmp_path_factory):
    """The synthetic VCF with PLANT made homozygous (first allele copied)."""
    d = tmp_path_factory.mktemp("planted")
    sample, chrom, start, end = PLANT
    out = d / "planted.vcf"
    with gzip.open(synthetic["vcf"], "rt") as src, open(out, "w") as dst:
        for line in src:
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    col = 9 + line.rstrip("\n").split("\t")[9:].index(sample)
                dst.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == chrom and start <= int(f[1]) <= end:
                gt, *rest = f[col].split(":")
                a = gt.replace("|", "/").split("/")[0]
                f[col] = ":".join([f"{a}|{a}", *rest])
                line = "\t".join(f) + "\n"
            dst.write(line)
    subprocess.run(["bgzip", "-f", str(out)], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(out) + ".gz"], check=True)
    return Path(str(out) + ".gz")


def make_cfg(tmp_path, synthetic, vcf, **params):
    raw = yaml.safe_load(synthetic["config"].read_text())
    raw["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    raw["input"]["vcf"]["files"] = [str(vcf)]
    raw["analyses"] = ["roh"]
    raw["params"] = {"roh": {**PARAMS, **params}}
    raw["figures"] = {"dpi": 72, "formats": ["png"]}
    tmp_path.mkdir(parents=True, exist_ok=True)
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(raw))
    return raw, p


def roh_dir(cfg):
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "diversity" / "roh"


def table(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


@pytest.fixture(scope="module")
def roh(run_snakemake, synthetic, planted, tmp_path_factory):
    cfg, p = make_cfg(tmp_path_factory.mktemp("roh"), synthetic, planted)
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg, res


def callable_length(bed_gz, regions=None):
    total = 0
    with gzip.open(bed_gz, "rt") as fh:
        for line in fh:
            c, a, b = line.split("\t")[:3]
            a, b = int(a), int(b)
            if regions is None:
                total += b - a
            else:
                for rc, rs, re_ in regions:
                    if rc == c:
                        total += max(0, min(b, re_) - max(a, rs - 1))
    return total


def test_the_planted_segment_is_found(roh):
    cfg, _res = roh
    sample, chrom, start, end = PLANT
    segs = [r for r in table(roh_dir(cfg) / "roh_segments.tsv") if r["code"] == sample and r["chrom"] == chrom]
    covered = sum(max(0, min(int(r["stop"]), end) - max(int(r["start"]), start) + 1) for r in segs)
    assert covered >= 0.8 * (end - start + 1), segs
    assert all(int(r["length"]) >= PARAMS["min_roh"] for r in table(roh_dir(cfg) / "roh_segments.tsv"))


def test_froh_is_roh_length_over_callable_length(roh):
    cfg, _res = roh
    mask = Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "prep" / "mask" / "groups"
    segs = table(roh_dir(cfg) / "roh_segments.tsv")
    rows = table(roh_dir(cfg) / "froh.tsv")
    assert len(rows) == 30 and {r["group"] for r in rows} == {"popA", "popB", "popC"}
    for r in rows:
        mine = [s for s in segs if s["code"] == r["code"]]
        in_roh = sum(int(s["callable_length"]) for s in mine)
        assert int(r["roh_length"]) == sum(int(s["length"]) for s in mine)
        assert int(r["roh_callable_length"]) == in_roh and int(r["callable_length"]) > 0
        assert float(r["froh"]) == pytest.approx(in_roh / int(r["callable_length"]), rel=1e-9)
        assert 0 <= float(r["froh"]) <= 1
        assert int(r["n_roh_nonmarginal"]) == sum(s["is_marginal"] == "False" for s in mine)
    # no missing genotype in the callable synthetic data: the denominator is the group's callable length
    for r in rows:
        assert int(r["callable_length"]) == sum(
            callable_length(mask / r["group"] / f"{c}.callable.bed.gz") for c in ("chr1", "chr2", "chr3"))
    planted_froh = next(float(r["froh"]) for r in rows if r["code"] == PLANT[0])
    others = sorted(float(r["froh"]) for r in rows if r["code"] != PLANT[0])
    assert planted_froh > others[len(others) // 2]  # above the median of unplanted samples


def test_each_sample_is_its_own_job(roh):
    cfg, _res = roh
    results = Path(cfg["paths"]["results"]) / cfg["dataset"]["name"]
    assert len(list((roh_dir(cfg) / "samples").glob("*.froh.tsv"))) == 30
    assert len(list((results / "benchmarks" / "diversity_roh_sample").glob("*.tsv"))) == 30


def test_froh_figure_by_group(roh):
    cfg, _res = roh
    for ext in ("png", "csv"):
        assert (roh_dir(cfg) / "figures" / f"roh_froh.{ext}").stat().st_size > 0


def test_region_set_restricts_both_roh_and_callable_length(run_snakemake, synthetic, planted, tmp_path):
    cfg, p = make_cfg(tmp_path, synthetic, planted, region_set="part")
    raw = yaml.safe_load(p.read_text())
    raw["regions"] = {"part": [{"chrom": "chr1", "start": 20_001, "end": 80_000}]}
    p.write_text(yaml.safe_dump(raw))
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    mask = Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "prep" / "mask" / "groups"
    segs = table(roh_dir(cfg) / "roh_segments.tsv")
    assert segs and all(r["chrom"] == "chr1" and int(r["start"]) >= 20_001 and int(r["stop"]) <= 80_000 for r in segs)
    row = next(r for r in table(roh_dir(cfg) / "froh.tsv") if r["code"] == PLANT[0])
    assert int(row["callable_length"]) == callable_length(mask / "popA" / "chr1.callable.bed.gz",
                                                          [("chr1", 20_001, 80_000)])


def test_weighting_and_missing_genotypes_are_registered(repo):
    from moira.validation import register_ids
    assert {"weighted-froh", "roh-missing-genotypes"} <= register_ids(repo / "docs" / "divergences.md")


def test_overlapping_and_touching_regions_are_merged():
    from moira.roh import region_intervals
    cfg = {"regions": {"r": [{"chrom": "c", "start": 40_000, "end": 100_000},
                             {"chrom": "c", "start": 1, "end": 60_000},
                             {"chrom": "c", "start": 100_001, "end": 150_000},
                             {"chrom": "c", "start": 200_000, "end": 210_000},
                             {"chrom": "d", "start": 1, "end": 5}]},
           "params": {"roh": {"region_set": "r"}}}
    assert region_intervals(cfg, "c") == [(1, 150_000), (200_000, 210_000)]


def test_missing_genotypes_are_not_read_as_homozygous():
    import numpy as np

    from moira.roh import sample_accessible
    accessible = np.ones(10, dtype=bool)
    pos = np.array([2, 5, 8])
    gv = np.array([[0, 1], [-1, -1], [0, 0]])
    assert sample_accessible(accessible, pos, gv).tolist() == [True] * 4 + [False] + [True] * 5
