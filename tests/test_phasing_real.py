"""Phasing through the workflow with the real SHAPEIT5 phase_common, named by the
MOIRA_SHAPEIT5 environment variable (a path or a command on the PATH); skipped
otherwise. On a simulated dataset of 3 x 20 samples whose raw VCF is unphased,
the phased stage is compared with the true (simulated) haplotypes, and two runs
with the same seed and one thread must give the same phased stage."""
import os
import shutil
from pathlib import Path

import pytest
import yaml

from moira.tables import read_tsv
from phasing_support import CHROMS, gts, unphased_copy

BINARY = shutil.which(os.environ.get("MOIRA_SHAPEIT5", ""))
pytestmark = pytest.mark.skipif(BINARY is None, reason="MOIRA_SHAPEIT5 does not name an executable phase_common")
# generous: a random phase gives about 0.5; SHAPEIT5 on 60 samples should stay well under this
MAX_SWITCH_ERROR = 0.25


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    """The simulated dataset, its true haplotypes and an unphased copy of its raw VCF."""
    from moira.synthetic import generate
    d = tmp_path_factory.mktemp("phasing_real_data")
    ds = generate(d, seed=11, chrom_length=200_000, samples_per_pop=20)
    vcf, _missing, truth = unphased_copy(ds["vcf"], d / "unphased")
    return ds, truth, vcf


def _run(run_snakemake, data, tmp: Path, *targets: str, manifest: Path | None = None):
    ds, _truth, vcf = data
    cfg = yaml.safe_load(ds["config"].read_text())
    cfg["paths"] = {"results": str(tmp / "r"), "scratch": str(tmp / "s")}
    cfg["input"]["vcf"] = {"files": [str(vcf)], "sites": "all", "phased": False}
    cfg["analyses"] = ["phasing", "h12"]
    cfg["tools"] = {"shapeit5": BINARY}
    cfg["params"] = {"phasing": {"threads": 1}}
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    cfg["dashboard"] = False
    if manifest:
        cfg["validation"] = {"manifest": str(manifest)}
    tmp.mkdir(parents=True, exist_ok=True)
    path = tmp / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(path, *targets)
    assert res.returncode == 0, res.stdout + res.stderr
    return Path(cfg["paths"]["scratch"]) / cfg["dataset"]["name"] / "stages" / "phased"


def switch_error(truth: dict, phased: dict[int, list[str]], chrom: str) -> tuple[int, int]:
    """(switches, opportunities) over every sample: at consecutive heterozygous
    sites called in both, a switch is a change of orientation against the truth."""
    switches = chances = 0
    n = len(next(iter(phased.values())))
    for s in range(n):
        prev = None
        for pos in sorted(phased):
            est, true = phased[pos][s], truth[(chrom, pos)][s]
            if "." in est or "." in true or est[0] == est[2]:
                continue
            same = est == true
            if prev is not None:
                chances += 1
                switches += same != prev
            prev = same
    return switches, chances


@pytest.fixture(scope="module")
def first_dir(tmp_path_factory):
    return tmp_path_factory.mktemp("phasing_real_1")


@pytest.fixture(scope="module")
def first(run_snakemake, data, first_dir):
    return _run(run_snakemake, data, first_dir)


def test_switch_error_against_the_true_haplotypes_is_low(first, data):
    _ds, truth, _vcf = data
    switches = chances = 0
    for chrom in CHROMS:
        s, c = switch_error(truth, gts(first / f"{chrom}.bcf"), chrom)
        switches, chances = switches + s, chances + c
    assert chances > 1000
    assert switches / chances < MAX_SWITCH_ERROR, switches / chances


def test_same_seed_and_one_thread_give_an_identical_phased_stage(first, run_snakemake, data, tmp_path):
    second = _run(run_snakemake, data, tmp_path)
    for chrom in CHROMS:
        assert gts(first / f"{chrom}.bcf") == gts(second / f"{chrom}.bcf"), chrom


def test_switch_error_validation_against_the_true_haplotypes_is_low(first, first_dir, run_snakemake, data):
    ds, _truth, _vcf = data
    tmp = first_dir  # the run of `first`: validation reads its phased stage
    manifest = tmp / "manifest.yaml"
    manifest.write_text(yaml.safe_dump({"references": [
        {"analysis": "phasing", "class": "B", "kind": "switch_error", "reference": str(ds["vcf"])}]}))
    _run(run_snakemake, data, tmp, "validate", manifest=manifest)
    name = yaml.safe_load(ds["config"].read_text())["dataset"]["name"]
    rows = read_tsv(tmp / "r" / name / "validation" / "report.tsv")
    assert [r["chrom"] for r in rows] == list(CHROMS)
    for r in rows:
        assert r["status"] == "measured" and float(r["max_difference"]) < MAX_SWITCH_ERROR, r
