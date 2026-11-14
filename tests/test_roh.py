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
        length = sum(int(s["length"]) for s in segs if s["code"] == r["code"])
        callable_bp = sum(callable_length(mask / r["group"] / f"{c}.callable.bed.gz") for c in ("chr1", "chr2", "chr3"))
        assert int(r["roh_length"]) == length and int(r["callable_length"]) == callable_bp
        assert float(r["froh"]) == pytest.approx(length / callable_bp, rel=1e-9)
    planted_froh = next(float(r["froh"]) for r in rows if r["code"] == PLANT[0])
    others = sorted(float(r["froh"]) for r in rows if r["code"] != PLANT[0])
    assert planted_froh > others[len(others) // 2]  # above the median of unplanted samples


def test_each_sample_is_its_own_job(roh):
    cfg, res = roh
    for code in ("S01", "S05", "S30"):
        assert (roh_dir(cfg) / "samples" / f"{code}.roh.tsv").exists()
    assert (res.stdout + res.stderr).count("rule diversity_roh_sample:") == 30


def test_froh_figure_by_group(roh):
    cfg, _res = roh
    for ext in ("png", "csv"):
        assert (roh_dir(cfg) / "figures" / f"roh_froh.{ext}").stat().st_size > 0


def test_region_set_restricts_both_roh_and_callable_length(run_snakemake, synthetic, planted, tmp_path):
    raw = yaml.safe_load(synthetic["config"].read_text())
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


def test_weighting_is_registered(repo):
    from moira.validation import register_ids
    assert "weighted-froh" in register_ids(repo / "docs" / "divergences.md")
