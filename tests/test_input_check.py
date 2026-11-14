"""Input check observed through the workflow: config + files in, report or
clear failure out."""
import copy
import hashlib
import json
import subprocess
from pathlib import Path

import pytest
import yaml


def report_path(cfg: dict) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "prep" / "input_check" / "report.json"


def make_dataset(tmp_path, *, records=None, samples=("S1", "S2", "S3", "S4"), contig_len=1000,
                 fai_len=None, index=True, phased=True, meta_extra=(), exclude=None,
                 groups=("g1", "g1", "g2", "g2")):
    """Hand-built tiny dataset so one thing at a time can be broken."""
    d = tmp_path / "ds"
    d.mkdir()
    recs = records if records is not None else [
        ("chr1", 10, "A", ".", "0|0 0|0 0|0 0|0"),
        ("chr1", 20, "C", "T", "0|1 0|0 1|1 0|0"),
        ("chr1", 30, "G", "A,C", "0|1 2|0 0|0 1|1"),
        ("chr1", 40, "T", "*,G", "0|1 0|0 0|0 0|0"),
        ("chr1", 50, "AT", "A", "0|0 0|1 0|0 0|0"),
    ]
    lines = ["##fileformat=VCFv4.2", f"##contig=<ID=chr1,length={contig_len}>",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)]
    for c, p, r, a, gts in recs:
        lines.append(f"{c}\t{p}\t.\t{r}\t{a}\t50\tPASS\t.\tGT\t" + gts.replace(" ", "\t"))
    plain = d / "t.vcf"
    plain.write_text("\n".join(lines) + "\n")
    vcf = d / "t.vcf.gz"
    with open(vcf, "wb") as fh:
        subprocess.run(["bgzip", "-c", str(plain)], check=True, stdout=fh)
    if index:
        subprocess.run(["tabix", "-p", "vcf", str(vcf)], check=True)
    (d / "ref.fa").write_text(">chr1\n" + "A" * 10 + "\n")
    (d / "ref.fa.fai").write_text(f"chr1\t{fai_len or contig_len}\t6\t10\t11\n")
    meta = d / "meta.txt"
    meta.write_text("code\tpop\n" + "".join(f"{s}\t{g}\n" for s, g in zip(samples, groups))
                    + "".join(f"{c}\t{g}\n" for c, g in meta_extra))
    cfg = {
        "dataset": {"name": "tiny"},
        "paths": {"results": str(d / "results"), "scratch": str(d / "scratch")},
        "input": {"vcf": {"files": [str(vcf)], "sites": "all", "phased": phased},
                  "reference": str(d / "ref.fa"),
                  "metadata": {"table": str(meta), "grouping_column": "pop"}},
        "genome": {"chromosomes": {"chr1": {"type": "autosome"}}},
        "analyses": [], "seed": 1,
    }
    if exclude is not None:
        (d / "excl.txt").write_text("\n".join(exclude) + "\n")
        cfg["input"]["metadata"]["exclude"] = str(d / "excl.txt")
    return cfg, d


def run_check(run_snakemake, tmp_path, cfg):
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return run_snakemake(p, "--forceall", str(report_path(cfg)))


def out(res):
    return res.stdout + res.stderr


def test_synthetic_input_passes_and_reports_counts(run_snakemake, synthetic):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    res = run_snakemake(synthetic["config"], str(report_path(cfg)))
    assert res.returncode == 0, out(res)
    rep = json.loads(report_path(cfg).read_text())
    assert rep["status"] == "passed"
    assert rep["samples"]["in_vcf"] == 30 and rep["samples"]["matched"] == 30
    assert rep["sites"]["total"] == 3 * 100_000
    assert rep["sites"]["variant"] > 0
    assert rep["sites"]["multiallelic"] >= 0 and "spanning_alleles" in rep["sites"] and "indels" in rep["sites"]
    assert sorted(rep["groups"]) == ["popA", "popB", "popC"]
    assert len(rep["contrasts"]) == 6
    assert rep["phasing"]["declared"] is True and rep["phasing"]["observed"] == "phased"


def test_counts_multiallelic_spanning_and_indels(run_snakemake, tmp_path):
    cfg, _ = make_dataset(tmp_path)
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode == 0, out(res)
    rep = json.loads(report_path(cfg).read_text())
    assert rep["sites"] == {"total": 5, "variant": 4, "multiallelic": 2,
                            "spanning_alleles": 1, "indels": 1, "dropped": 2}


def test_exclusion_list_shrinks_groups_and_flags_small_ones(run_snakemake, tmp_path):
    cfg, _ = make_dataset(tmp_path, exclude=["S1"])
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode == 0, out(res)
    rep = json.loads(report_path(cfg).read_text())
    assert rep["groups"] == {"g1": 1, "g2": 2}
    assert rep["min_group_size"] == 8 and rep["small_groups"] == ["g1", "g2"]


def test_vcf_samples_missing_from_metadata_are_reported_unmatched(run_snakemake, tmp_path):
    cfg, _ = make_dataset(tmp_path, samples=("S1", "S2", "S3", "S4", "S5"),
                          records=[("chr1", 20, "C", "T", "0|1 0|0 1|1 0|0 0|0")],
                          groups=("g1", "g1", "g2", "g2", "g2"))
    # S5 is in the VCF and the table, but then drop it from the table
    meta = Path(cfg["input"]["metadata"]["table"])
    meta.write_text("".join(l for l in meta.read_text().splitlines(True) if not l.startswith("S5")))
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode == 0, out(res)
    rep = json.loads(report_path(cfg).read_text())
    assert rep["samples"]["unmatched_in_vcf"] == ["S5"]


def test_metadata_sample_absent_from_vcf_fails(run_snakemake, tmp_path):
    cfg, _ = make_dataset(tmp_path, meta_extra=[("GHOST", "g1")])
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode != 0
    assert "GHOST" in out(res) and "not in the VCF" in out(res)


def test_missing_index_fails(run_snakemake, tmp_path):
    cfg, _ = make_dataset(tmp_path, index=False)
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode != 0 and "no index" in out(res)


def test_contig_length_mismatch_with_reference_fails(run_snakemake, tmp_path):
    cfg, _ = make_dataset(tmp_path, fai_len=999)
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode != 0
    assert "chr1" in out(res) and "length" in out(res)


def test_declared_chromosome_absent_from_vcf_fails(run_snakemake, tmp_path):
    cfg, _ = make_dataset(tmp_path)
    cfg["genome"]["chromosomes"]["chr9"] = {"type": "autosome"}
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode != 0 and "chr9" in out(res)


def test_haploid_genotypes_fail(run_snakemake, tmp_path):
    cfg, _ = make_dataset(tmp_path, records=[("chr1", 20, "C", "T", "0 0|0 1|1 0|0")])
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode != 0 and "ploidy" in out(res)


def test_unphased_genotypes_with_phased_declared_fail(run_snakemake, tmp_path):
    cfg, _ = make_dataset(tmp_path, records=[("chr1", 20, "C", "T", "0/1 0|0 1|1 0|0")])
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode != 0 and "phas" in out(res)


def test_phased_file_declared_unphased_only_warns(run_snakemake, tmp_path):
    cfg, _ = make_dataset(tmp_path, phased=False)
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode == 0, out(res)
    rep = json.loads(report_path(cfg).read_text())
    assert any("phased" in w for w in rep["warnings"])


def test_checksum_manifest_verified(run_snakemake, tmp_path):
    cfg, d = make_dataset(tmp_path)
    vcf = Path(cfg["input"]["vcf"]["files"][0])
    good = hashlib.sha256(vcf.read_bytes()).hexdigest()
    manifest = d / "sums.sha256"
    manifest.write_text(f"{good}  {vcf.name}\n")
    cfg["input"]["vcf"]["checksums"] = str(manifest)
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode == 0, out(res)
    manifest.write_text(f"{'0' * 64}  {vcf.name}\n")
    res = run_check(run_snakemake, tmp_path, copy.deepcopy(cfg))
    assert res.returncode != 0 and "checksum" in out(res)


def test_rename_table_aligns_vcf_and_metadata_names(run_snakemake, tmp_path):
    cfg, d = make_dataset(tmp_path, samples=("x1", "x2", "x3", "x4"))
    meta = Path(cfg["input"]["metadata"]["table"])
    meta.write_text("code\tpop\nS1\tg1\nS2\tg1\nS3\tg2\nS4\tg2\n")
    (d / "rename.tsv").write_text("x1\tS1\nx2\tS2\nx3\tS3\nx4\tS4\n")
    cfg["input"]["vcf"]["rename"] = {"table": str(d / "rename.tsv")}
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode == 0, out(res)
    rep = json.loads(report_path(cfg).read_text())
    assert rep["samples"]["matched"] == 4


def test_malformed_checksum_manifest_gives_a_clear_error(run_snakemake, tmp_path):
    cfg, d = make_dataset(tmp_path)
    (d / "sums").write_text("justonetoken\n")
    cfg["input"]["vcf"]["checksums"] = str(d / "sums")
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode != 0 and "malformed" in out(res) and "Traceback" not in out(res)


def test_malformed_rename_table_gives_a_clear_error(run_snakemake, tmp_path):
    cfg, d = make_dataset(tmp_path)
    (d / "rn.tsv").write_text("no_tab_here\n")
    cfg["input"]["vcf"]["rename"] = {"table": str(d / "rn.tsv")}
    res = run_check(run_snakemake, tmp_path, cfg)
    assert res.returncode != 0 and "malformed" in out(res)
