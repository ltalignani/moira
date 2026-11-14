"""Callable-site mask observed through the workflow, against the known
simulated callable sites; plus narrow tests for the mask switch."""
import subprocess
from pathlib import Path

import numpy as np
import pytest
import yaml

from moira.mask import load_bool_array, mask_path, use_mask
from test_input_check import make_dataset


def mask_file(cfg, mask, chrom):
    base = Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "prep" / "mask"
    return base / ("global" if mask == "global" else f"groups/{mask}") / f"{chrom}.callable.bed.gz"


def truth_array(truth_bed: Path, chrom: str, length: int) -> np.ndarray:
    arr = np.zeros(length, dtype=bool)  # True = uncallable
    for line in truth_bed.read_text().splitlines():
        c, a, b = line.split("\t")
        if c == chrom:
            arr[int(a):int(b)] = True
    return ~arr


@pytest.fixture(scope="module")
def mask_run(run_snakemake, synthetic, tmp_path_factory):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    targets = [str(mask_file(cfg, m, "chr1")) for m in ("global", "popA", "popB", "popC")]
    res = run_snakemake(synthetic["config"], *targets)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg


@pytest.mark.parametrize("mask", ["global", "popA", "popB", "popC"])
def test_masks_match_simulated_callable_sites(mask_run, synthetic, mask):
    got = load_bool_array(mask_file(mask_run, mask, "chr1"), 100_000, "chr1")
    want = truth_array(synthetic["uncallable_truth"], "chr1", 100_000)
    assert want.sum() < 100_000 and (~want).sum() > 0  # truth is non-trivial
    assert (got == want).all(), f"{(got != want).sum()} sites differ"


def test_mask_filters_a_vcf(mask_run, synthetic):
    bed = mask_file(mask_run, "global", "chr1")
    res = subprocess.run(["bcftools", "view", "-H", "-T", str(bed), "-r", "chr1", str(synthetic["vcf"])],
                         capture_output=True, text=True)
    assert res.returncode == 0
    assert len(res.stdout.splitlines()) == truth_array(synthetic["uncallable_truth"], "chr1", 100_000).sum()


def test_thresholds_are_config_parameters(run_snakemake, synthetic, tmp_path):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["mask"] = {"depth_max_factor": 0.99}  # keeps only the lower-depth half of good sites
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(p, str(mask_file(cfg, "global", "chr1")))
    assert res.returncode == 0, res.stdout + res.stderr
    got = load_bool_array(mask_file(cfg, "global", "chr1"), 100_000, "chr1")
    default = truth_array(synthetic["uncallable_truth"], "chr1", 100_000)
    assert 0 < got.sum() < default.sum() * 0.8


def test_external_mask_is_intersected(run_snakemake, synthetic, tmp_path):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    ext = tmp_path / "ext.bed"
    ext.write_text("chr1\t0\t50000\n")
    cfg["input"]["external_mask"] = str(ext)
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(p, str(mask_file(cfg, "global", "chr1")))
    assert res.returncode == 0, res.stdout + res.stderr
    got = load_bool_array(mask_file(cfg, "global", "chr1"), 100_000, "chr1")
    want = truth_array(synthetic["uncallable_truth"], "chr1", 100_000)
    want[50_000:] = False
    assert (got == want).all()


def test_variants_only_vcf_without_external_mask_warns_and_uses_chromosome_length(run_snakemake, tmp_path):
    from test_input_check import report_path
    cfg, d = make_dataset(tmp_path, contig_len=1000)
    cfg["input"]["vcf"]["sites"] = "variants"
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(p, str(mask_file(cfg, "global", "chr1")))
    assert res.returncode == 0, res.stdout + res.stderr
    assert "chromosome length" in res.stdout + res.stderr
    got = load_bool_array(mask_file(cfg, "global", "chr1"), 1000, "chr1")
    assert got.all()


def test_mask_can_be_switched_off_per_analysis():
    cfg = {"params": {"fst": {"use_mask": False}}}
    assert use_mask(cfg, "fst") is False
    assert use_mask(cfg, "pi_theta_tajima") is True
    assert use_mask({}, "fst") is True


def test_analysis_uses_group_or_global_mask():
    cfg = {"paths": {"results": "/r"}, "dataset": {"name": "d"}}
    g = mask_path(cfg, "pi_theta_tajima", "chr1", group="popA")
    assert "groups/popA" in str(g) and str(g).endswith("chr1.callable.bed.gz")
    glob = mask_path(cfg, "fst", "chr1")
    assert "global" in str(glob)
    assert mask_path({**cfg, "params": {"fst": {"use_mask": False}}}, "fst", "chr1") is None
