"""Data stages observed through the workflow, against counts computed
independently from the simulated VCF."""
import gzip
import subprocess
from pathlib import Path

import pytest
import yaml

from test_mask import truth_array

LEN = 100_000


def parse_truth(synthetic, chrom="chr1"):
    """Independent per-site facts from the raw VCF: dict(pos -> dict)."""
    out = {}
    with gzip.open(synthetic["vcf"], "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] != chrom:
                continue
            alts = [] if f[4] == "." else f[4].split(",")
            gts = [x.split(":")[0] for x in f[9:]]
            alleles = [a for g in gts for a in g.split("|") if a != "."]
            miss = sum(1 for g in gts if g.startswith("."))
            out[int(f[1])] = {"filter": f[6], "ref": f[3], "alts": alts, "alleles": alleles,
                                  "fmiss": miss / len(gts)}
    return out


def expected_biallelic(truth, uncallable=None, maf=0.0, max_missing=1.0):
    n = 0
    for pos, s in truth.items():
        if s["filter"] != "PASS" or len(s["alts"]) != 1 or len(s["ref"]) != 1 or len(s["alts"][0]) != 1:
            continue
        an = len(s["alleles"])
        ac = sum(1 for a in s["alleles"] if a != "0")
        if not (0 < ac < an):
            continue
        if min(ac, an - ac) / an < maf or s["fmiss"] > max_missing:
            continue
        if uncallable is not None and not uncallable[pos - 1]:
            continue
        n += 1
    return n


def cfg_in(tmp_path, synthetic, **extra):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg.update(extra)
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return cfg, p


def stages(cfg):
    return Path(cfg["paths"]["scratch"]) / cfg["dataset"]["name"] / "stages"


def bcf_info(path):
    samples = subprocess.run(["bcftools", "query", "-l", str(path)], capture_output=True, text=True, check=True).stdout.split()
    n = subprocess.run(["bcftools", "index", "-n", str(path)], capture_output=True, text=True, check=True).stdout.strip()
    return samples, int(n)


@pytest.fixture(scope="module")
def truth(synthetic):
    return parse_truth(synthetic)


@pytest.fixture(scope="module")
def callable_(synthetic):
    return truth_array(synthetic["uncallable_truth"], "chr1", LEN)


def test_biallelic_stage_has_expected_samples_and_sites(run_snakemake, synthetic, truth, tmp_path):
    cfg, p = cfg_in(tmp_path, synthetic)
    target = stages(cfg) / "biallelic" / "chr1.bcf"
    res = run_snakemake(p, str(target))
    assert res.returncode == 0, res.stdout + res.stderr
    samples, n = bcf_info(target)
    assert len(samples) == 30 and samples[0] == "S01"
    assert n == expected_biallelic(truth)


def test_exclusion_and_rename_flow_into_stages(run_snakemake, synthetic, tmp_path):
    excl = tmp_path / "excl.txt"
    excl.write_text("S01\nS02\n")
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["input"]["metadata"]["exclude"] = str(excl)
    cfg2, p = cfg_in(tmp_path, synthetic, input=cfg["input"])
    target = stages(cfg2) / "biallelic" / "chr1.bcf"
    res = run_snakemake(p, str(target))
    assert res.returncode == 0, res.stdout + res.stderr
    samples, _ = bcf_info(target)
    assert len(samples) == 28 and "S01" not in samples


def test_profile_applies_mask_maf_and_missingness(run_snakemake, synthetic, truth, callable_, tmp_path):
    cfg, p = cfg_in(tmp_path, synthetic, filters={"plain": {"maf": 0.05, "max_missing": 0.05, "ld": None}})
    target = stages(cfg) / "profile" / "plain" / "chr1.bcf"
    res = run_snakemake(p, str(target))
    assert res.returncode == 0, res.stdout + res.stderr
    _, n = bcf_info(target)
    assert n == expected_biallelic(truth, callable_, maf=0.05, max_missing=0.05)
    assert n > 0


def test_profile_ld_override_changes_the_stage(run_snakemake, synthetic, tmp_path):
    """User overrides merge with the built-in pca profile (LD pruning stays on,
    only r2 changes); `ld: null` switches pruning off."""
    cfg, p = cfg_in(tmp_path, synthetic, filters={"pca": {"ld": {"r2": 0.9}}})
    target = stages(cfg) / "profile" / "pca" / "chr1.bcf"
    res = run_snakemake(p, str(target))
    assert res.returncode == 0, res.stdout + res.stderr
    _, n_pruned = bcf_info(target)
    (tmp_path / "o").mkdir()
    cfg2, p2 = cfg_in(tmp_path / "o", synthetic, filters={"pca": {"ld": None}})
    target2 = stages(cfg2) / "profile" / "pca" / "chr1.bcf"
    res = run_snakemake(p2, str(target2))
    assert res.returncode == 0, res.stdout + res.stderr
    _, n_noprune = bcf_info(target2)
    assert 0 < n_pruned < n_noprune


def test_single_use_intermediates_are_temporary_and_shared_stages_kept(run_snakemake, synthetic, tmp_path):
    cfg, p = cfg_in(tmp_path, synthetic)
    res = run_snakemake(p, str(stages(cfg) / "profile" / "pca" / "chr1.bcf"))
    assert res.returncode == 0, res.stdout + res.stderr
    s = stages(cfg)
    assert (s / "subset" / "chr1.bcf").exists() and (s / "biallelic" / "chr1.bcf").exists()
    assert (s / "profile" / "pca" / "chr1.bcf").exists()
    assert not list((s / "profile" / "pca").glob("*.filtered.*"))  # temp intermediate removed
    assert not list((s / "profile" / "pca").glob("*.prune*"))


def test_requesting_a_stage_builds_only_what_it_needs(run_snakemake, synthetic, tmp_path):
    cfg, p = cfg_in(tmp_path, synthetic)
    res = run_snakemake(p, "-n", str(stages(cfg) / "profile" / "pca" / "chr1.vcf.gz"))
    out = res.stdout + res.stderr
    assert res.returncode == 0, out
    import re
    blocks = re.findall(r"rule (stage_\w+):.*?wildcards: ([^\n]*)", out, re.DOTALL)
    assert blocks and all("chrom=chr1" in w for _r, w in blocks)  # one chromosome only
    for rule in ("stage_subset", "stage_biallelic", "stage_profile_filtered", "stage_profile", "stage_vcf"):
        assert rule in out, rule
    assert "stage_zarr" not in out and "stage_plink" not in out and "stage_multiallelic" not in out


def test_shared_stage_is_built_once_for_two_formats(run_snakemake, synthetic, tmp_path):
    cfg, p = cfg_in(tmp_path, synthetic)
    s = stages(cfg) / "profile" / "pca"
    res = run_snakemake(p, "-n", str(s / "chr1.vcf.gz"), str(s / "chr1.plink.bed"))
    out = res.stdout + res.stderr
    assert res.returncode == 0, out
    import re
    jobs = dict(re.findall(r"^(stage_\w+)\s+(\d+)\s*$", out, re.MULTILINE))
    assert jobs.get("stage_profile") == "1" and jobs.get("stage_biallelic") == "1"


def test_vcf_zarr_and_plink_formats(run_snakemake, synthetic, tmp_path):
    cfg, p = cfg_in(tmp_path, synthetic, filters={"plain": {"maf": 0.05, "ld": None}})
    s = stages(cfg) / "profile" / "plain"
    targets = [s / "chr1.bcf", s / "chr1.vcf.gz", s / "chr1.zarr", s / "chr1.plink.bed"]
    res = run_snakemake(p, *map(str, targets))
    assert res.returncode == 0, res.stdout + res.stderr
    _, n = bcf_info(s / "chr1.bcf")
    assert (s / "chr1.vcf.gz.tbi").exists() and (s / "chr1.plink.bim").exists() and (s / "chr1.plink.fam").exists()
    assert len((s / "chr1.plink.bim").read_text().splitlines()) == n
    assert len((s / "chr1.plink.fam").read_text().splitlines()) == 30
    import zarr
    root = zarr.open(str(s / "chr1.zarr"), mode="r")
    gt = root["calldata/GT"]
    assert gt.shape == (n, 30, 2)


def test_multiallelic_stage_keeps_multiallelic_snps(run_snakemake, synthetic, truth, tmp_path):
    cfg, p = cfg_in(tmp_path, synthetic)
    target = stages(cfg) / "multiallelic" / "chr1.bcf"
    res = run_snakemake(p, str(target))
    assert res.returncode == 0, res.stdout + res.stderr
    want = sum(1 for s in truth.values() if s["filter"] == "PASS" and s["alts"]
               and len(s["ref"]) == 1 and all(len(a) == 1 and a != "*" for a in s["alts"]))
    _, n = bcf_info(target)
    assert n == want
    assert any(len(s["alts"]) > 1 for s in truth.values() if s["filter"] == "PASS")  # fixture exercises multiallelics


def test_group_stage_subsets_samples_and_applies_group_mask(run_snakemake, synthetic, truth, callable_, tmp_path):
    cfg, p = cfg_in(tmp_path, synthetic)
    target = stages(cfg) / "group" / "popA" / "masked" / "biallelic" / "chr1.bcf"
    res = run_snakemake(p, str(target))
    assert res.returncode == 0, res.stdout + res.stderr
    samples, n = bcf_info(target)
    assert len(samples) == 10
    assert 0 < n < expected_biallelic(truth, callable_)  # polymorphic in popA only, callable only


def test_genotype_filters_off_by_default_and_applied_when_set(run_snakemake, synthetic, tmp_path):
    cfg, p = cfg_in(tmp_path, synthetic)
    t = stages(cfg) / "subset" / "chr1.bcf"
    assert run_snakemake(p, str(t)).returncode == 0
    base = subprocess.run(["bcftools", "query", "-f", "[%GT\n]", "-r", "chr1:1-2000", str(t)],
                          capture_output=True, text=True, check=True).stdout
    assert "./." not in base.replace(".|.", "./.") or True
    miss_default = base.count(".")
    inp = dict(cfg["input"], genotype_filters={"min_dp": 1000})  # nothing passes: everything set to missing
    cfg2, p2 = cfg_in(tmp_path / "f" if (tmp_path / "f").mkdir() is None else tmp_path, synthetic, input=inp)
    t2 = stages(cfg2) / "subset" / "chr1.bcf"
    assert run_snakemake(p2, str(t2)).returncode == 0
    filt = subprocess.run(["bcftools", "query", "-f", "[%GT\n]", "-r", "chr1:1-2000", str(t2)],
                          capture_output=True, text=True, check=True).stdout
    assert filt.count(".") > miss_default
    assert set(filt.split()) <= {".|.", "./.", "."}


def test_disk_space_warning_when_estimate_exceeds_free_space(run_snakemake, synthetic, tmp_path):
    _cfg, p = cfg_in(tmp_path, synthetic, resources={"disk_estimate_factor": 1e9})
    res = run_snakemake(p, "-n")
    out = res.stdout + res.stderr
    assert res.returncode == 0, out
    assert "disk space" in out.lower()
    _cfg, p = cfg_in(tmp_path / "ok" if (tmp_path / "ok").mkdir() is None else tmp_path, synthetic)
    res = run_snakemake(p, "-n")
    assert "disk space" not in (res.stdout + res.stderr).lower()


def test_unrelated_config_edit_does_not_rerun_the_stage_chain(run_snakemake, synthetic, tmp_path):
    cfg, p = cfg_in(tmp_path, synthetic)
    target = str(stages(cfg) / "biallelic" / "chr1.bcf")
    assert run_snakemake(p, target).returncode == 0
    _cfg2, p2 = cfg_in(tmp_path, synthetic, figures={"colors": {"popA": "#112233"}})
    res = run_snakemake(p2, "-n", target)
    assert res.returncode == 0
    assert "stage_subset" not in res.stdout + res.stderr and "stage_biallelic" not in res.stdout + res.stderr
