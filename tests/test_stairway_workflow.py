"""Stairway Plot 2 through the workflow on the synthetic dataset, with the real
Java classes. The pinned archive is taken from the local copy named by the
MOIRA_STAIRWAY environment variable (the Stairway Plot 2 repository folder or the
archive itself); skipped otherwise."""
import gzip
import os
import subprocess
from pathlib import Path

import pytest
import yaml

from moira.mask import load_bool_array, mask_bed
from moira.tables import read_tsv

ARCHIVE = os.environ.get("MOIRA_STAIRWAY", "")
pytestmark = pytest.mark.skipif(not ARCHIVE or not Path(ARCHIVE).exists(),
                                reason="MOIRA_STAIRWAY does not name a Stairway Plot 2 copy")
GROUPS = ("popA", "popB", "popC")
NINPUT = 4
LENGTH = 100_000  # synthetic chromosomes (conftest)


def make_cfg(tmp_path, dataset, params=None, species=None, regions=None, vcf=None):
    cfg = yaml.safe_load(dataset["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ["stairway_plot"]
    cfg["species"] = {**cfg["species"], **(species or {})}
    cfg["params"] = {"stairway_plot": {"ninput": NINPUT, "archive": ARCHIVE, "install_dir": str(tmp_path / "sw"),
                                       **(params or {})}}
    if regions:
        cfg["regions"] = regions
    if vcf:
        cfg["input"]["vcf"].update(vcf)
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    cfg["dashboard"] = False
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return cfg, path


def out_dir(cfg) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "demography" / "stairway_plot"


def run(run_snakemake, dataset, tmp_path, *targets, **kw):
    cfg, path = make_cfg(tmp_path, dataset, **kw)
    res = run_snakemake(path, *(str(out_dir(cfg) / t) for t in targets))
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg, out_dir(cfg)


def callable_bases(cfg, group, regions=None) -> int:
    total = 0
    for chrom in cfg["genome"]["chromosomes"]:
        mask = load_bool_array(mask_bed(cfg, group, chrom), LENGTH, chrom)
        if regions:
            inside = mask.copy()
            inside[:] = False
            for r in regions:
                if r["chrom"] == chrom:
                    inside[r["start"] - 1:r["end"]] = True
            mask &= inside
        total += int(mask.sum())
    return total


@pytest.fixture(scope="module")
def full(run_snakemake, synthetic, tmp_path_factory):
    return run(run_snakemake, synthetic, tmp_path_factory.mktemp("stairway"))


def test_every_training_call_succeeds(full):
    _, out = full
    for g in GROUPS:
        statuses = [yaml.safe_load(p.read_text()) for p in (out / "runs" / g).glob("q*/i*/status.json")]
        assert len(statuses) == 4 * NINPUT
        assert all(s["status"] == "ok" for s in statuses), g
        assert len({s["seed"] for s in statuses}) == len(statuses)


def test_folded_spectrum_with_projection_and_callable_length(full):
    cfg, out = full
    for g in GROUPS:
        rows = read_tsv(out / f"{g}.spectrum.tsv")
        n = int(rows[0]["n"])
        assert 5 <= n <= 20  # 10 diploids per group
        assert rows[0]["folded"] == "True"
        assert [int(r["bin"]) for r in rows] == list(range(1, n // 2 + 1))
        assert int(rows[0]["retained_sites"]) >= 0.9 * int(rows[0]["polymorphic_sites"])
        assert int(rows[0]["dropped_ancestral"]) == 0
        assert sum(float(r["sites"]) for r in rows) <= int(rows[0]["retained_sites"]) + 1e-6
        assert int(rows[0]["callable_length"]) == callable_bases(cfg, g)


def test_summary_and_training_tables(full):
    _, out = full
    for g in GROUPS:
        summary = read_tsv(out / f"{g}.summary.tsv")
        assert list(summary[0]) == ["generation", "year", "ne", "ne_low", "ne_high"]
        assert len(summary) > 2
        for r in summary:
            assert 0 < float(r["ne_low"]) <= float(r["ne"]) <= float(r["ne_high"])
            assert float(r["year"]) == pytest.approx(float(r["generation"]) * 1.0)  # generation_time 1
        training = read_tsv(out / f"{g}.training.tsv")
        n = int(read_tsv(out / f"{g}.spectrum.tsv")[0]["n"])
        assert [int(r["nrand"]) for r in training] == [k * (n - 1) // 4 for k in range(1, 5)]
        assert [int(r["breakpoints"]) for r in training] == [min(k * (n - 1) // 4, n - 2) for k in range(1, 5)]
        assert [r["chosen"] for r in training].count("True") == 1
        assert all(int(r["succeeded"]) == NINPUT for r in training)


def test_figures_are_drawn(full):
    _, out = full
    names = [*(f"stairway_plot_{g}" for g in GROUPS), "stairway_plot_overlay",
             *(f"stairway_plot_spectrum_{g}" for g in GROUPS)]
    for name in names:
        assert (out / "figures" / f"{name}.png").stat().st_size > 0, name


def test_same_seed_gives_identical_results(full, run_snakemake, synthetic, tmp_path):
    _, out = full
    _, again = run(run_snakemake, synthetic, tmp_path, "popA.summary.tsv")
    assert (again / "popA.summary.tsv").read_bytes() == (out / "popA.summary.tsv").read_bytes()
    assert (again / "popA.training.tsv").read_bytes() == (out / "popA.training.tsv").read_bytes()


def test_callable_length_is_restricted_to_the_region_set(run_snakemake, synthetic, tmp_path):
    regions = [{"chrom": "chr1", "start": 1, "end": 60_000}, {"chrom": "chr2", "start": 20_001, "end": 90_000}]
    cfg, out = run(run_snakemake, synthetic, tmp_path, "popB.spectrum.tsv",
                   params={"region_set": "part"}, regions={"part": regions})
    assert int(read_tsv(out / "popB.spectrum.tsv")[0]["callable_length"]) == callable_bases(cfg, "popB", regions)


def test_fixed_projection(run_snakemake, synthetic, tmp_path):
    _, out = run(run_snakemake, synthetic, tmp_path, "popA.spectrum.tsv", params={"projection": 12})
    rows = read_tsv(out / "popA.spectrum.tsv")
    assert rows[0]["n"] == "12" and len(rows) == 6


def annotate_ancestral(src: Path, dest: Path) -> None:
    """Copy of the VCF with INFO/AA: REF at most sites, missing at every 7th
    variant, a third base (neither allele) at every 11th."""
    with gzip.open(src, "rt") as fh, open(dest.with_suffix(""), "w") as out:
        k = 0
        for line in fh:
            if line.startswith("##"):
                out.write(line)
                continue
            if line.startswith("#"):
                out.write('##INFO=<ID=AA,Number=1,Type=String,Description="Ancestral allele">\n' + line)
                continue
            f = line.split("\t")
            if f[4] != ".":
                k += 1
                aa = "." if k % 7 == 0 else next(b for b in "ACGT" if b not in (f[3], f[4])) if k % 11 == 0 else f[3]
                f[7] = f"AA={aa}"
            out.write("\t".join(f))
    subprocess.run(["bgzip", "-f", str(dest.with_suffix(""))], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(dest)], check=True)


def test_unfolded_spectrum_on_the_derived_allele(run_snakemake, synthetic, tmp_path):
    vcf = tmp_path / "aa.vcf.gz"
    tmp_path.mkdir(parents=True, exist_ok=True)
    annotate_ancestral(synthetic["vcf"], vcf)
    _, out = run(run_snakemake, synthetic, tmp_path / "w", "popA.summary.tsv",
                 vcf={"files": [str(vcf)], "ancestral": "AA"})
    rows = read_tsv(out / "popA.spectrum.tsv")
    n = int(rows[0]["n"])
    assert rows[0]["folded"] == "False"
    assert [int(r["bin"]) for r in rows] == list(range(1, n))
    dropped, poly = int(rows[0]["dropped_ancestral"]), int(rows[0]["polymorphic_sites"])
    assert 0.1 * poly < dropped < 0.3 * poly  # about 1/7 + 1/11 of the sites
    assert int(rows[0]["retained_sites"]) <= poly - dropped
    assert read_tsv(out / "popA.summary.tsv")


def test_mutation_rate_and_generation_time_are_required(run_snakemake, synthetic, tmp_path):
    cfg, path = make_cfg(tmp_path, synthetic)
    del cfg["species"]["mutation_rate"], cfg["species"]["generation_time"]
    path.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(path, "-n")
    assert res.returncode != 0
    assert "requires species.mutation_rate" in res.stdout + res.stderr
    assert "requires species.generation_time" in res.stdout + res.stderr


def test_implausible_mutation_rate_draws_a_warning(run_snakemake, synthetic, tmp_path):
    _, path = make_cfg(tmp_path, synthetic, species={"mutation_rate": 1e-5})
    res = run_snakemake(path, "-n")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "per site per generation" in res.stdout + res.stderr
