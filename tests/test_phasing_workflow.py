"""Phasing (optional module `phasing`) through the workflow, with the SHAPEIT5
stand-in (tests/bin/fake_shapeit5). The synthetic dataset has 30 samples, under
SHAPEIT5's floor of 50, so these tests simulate their own: 3 x 20 samples.
Config checks run as dry runs; the real-binary checks (switch error against the
true haplotypes, reproducibility) are in test_phasing_real.py."""
import re
import stat
from pathlib import Path

import pytest
import yaml

from dashboard_support import entry_html, entry_order, notes, overview_value
from moira.tables import read_tsv
from phasing_support import CHROMS, FAKE, gts, sh, unphased_copy


@pytest.fixture(scope="module")
def big(tmp_path_factory):
    from moira.synthetic import generate
    return generate(tmp_path_factory.mktemp("phasing_data"), seed=7, chrom_length=100_000, samples_per_pop=20)


def make_cfg(tmp_path, dataset, analyses=("phasing", "h12"), binary=FAKE, params=None, **over):
    cfg = yaml.safe_load(dataset["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["input"]["vcf"]["phased"] = False
    cfg["analyses"] = list(analyses)
    cfg["tools"] = {"shapeit5": str(binary)}
    cfg["params"] = params or {}
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    cfg["dashboard"] = False
    for k, v in over.items():
        cfg[k] = v
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return cfg, path


def dry(run_snakemake, path):
    res = run_snakemake(path, "--dry-run")
    return res, res.stdout + res.stderr


def _script(tmp_path, name, body):
    p = tmp_path / name
    p.write_text("#!/bin/sh\n" + body)
    p.chmod(p.stat().st_mode | stat.S_IXUSR)
    return p


# ---- config, observed through dry runs ------------------------------------------
def test_a_binary_without_the_shapeit5_banner_is_refused(run_snakemake, big, tmp_path):
    other = _script(tmp_path, "phase_common", "echo usage\n")
    _cfg, path = make_cfg(tmp_path, big, binary=other)
    res, out = dry(run_snakemake, path)
    assert res.returncode != 0
    assert "tools.shapeit5" in out and "[SHAPEIT5]" in out


def test_the_stand_in_passes_the_startup_check(run_snakemake, big, tmp_path):
    _cfg, path = make_cfg(tmp_path, big)
    res, out = dry(run_snakemake, path)
    assert res.returncode == 0, out


def test_phasing_and_a_phased_vcf_are_refused_together(run_snakemake, big, tmp_path):
    cfg, _ = make_cfg(tmp_path, big)
    cfg["input"]["phased_vcf"] = {"files": [str(big["vcf"])]}
    path = tmp_path / "cfg2.yaml"
    path.write_text(yaml.safe_dump(cfg))
    res, out = dry(run_snakemake, path)
    assert res.returncode != 0
    assert "phasing" in out and "input.phased_vcf" in out and "choose one" in out


def test_fewer_than_50_samples_are_refused_naming_the_shapeit5_limit(run_snakemake, synthetic, tmp_path):
    _cfg, path = make_cfg(tmp_path, synthetic)  # 30 samples
    res, out = dry(run_snakemake, path)
    assert res.returncode != 0
    assert "30 samples" in out and "SHAPEIT5" in out and "50" in out


def test_phasing_without_a_recombination_rate_is_refused(run_snakemake, big, tmp_path):
    cfg, _ = make_cfg(tmp_path, big)
    del cfg["species"]["recombination_rate"]
    path = tmp_path / "cfg2.yaml"
    path.write_text(yaml.safe_dump(cfg))
    res, out = dry(run_snakemake, path)
    assert res.returncode != 0
    assert "phasing" in out and "species.recombination_rate" in out


def test_phasing_without_a_haplotype_based_analysis_warns_and_does_not_run(run_snakemake, big, tmp_path):
    _cfg, path = make_cfg(tmp_path, big, analyses=("phasing", "fst"))
    res, out = dry(run_snakemake, path)
    assert res.returncode == 0, out
    assert "no haplotype-based analysis" in out and "phasing not run" in out
    assert "phasing_run" not in out and "phasing_summary" not in out


def test_phasing_takes_precedence_over_a_raw_vcf_declared_phased(run_snakemake, big, tmp_path):
    cfg, _ = make_cfg(tmp_path, big)
    cfg["input"]["vcf"]["phased"] = True
    path = tmp_path / "cfg2.yaml"
    path.write_text(yaml.safe_dump(cfg))
    res, out = dry(run_snakemake, path)
    assert res.returncode == 0, out
    assert "not the raw VCF declared phased" in out
    assert "phasing_run" in out


def test_parameters_are_checked(run_snakemake, big, tmp_path):
    _cfg, path = make_cfg(tmp_path, big, params={"phasing": {"threads": 0, "ne": -5, "pbwt_mac": "x",
                                                             "seed_check": "yes"}})
    res, out = dry(run_snakemake, path)
    assert res.returncode != 0
    assert all(f"params.phasing.{k}" in out for k in ("threads", "ne", "pbwt_mac", "seed_check"))


def write_map(path, chroms=CHROMS, length=100_000, cm_per_bp=1e-6, rows=None):
    """A genetic map in Moira's format (`chrom pos cM`): three points per chromosome."""
    rows = rows or [f"{c}\t{p}\t{p * cm_per_bp:g}" for c in chroms for p in (1, length // 2, length)]
    path.write_text("chrom\tpos\tcM\n" + "\n".join(rows) + "\n")
    return path


def map_cfg(tmp_path, dataset, genetic_map, **kw):
    cfg, _ = make_cfg(tmp_path, dataset, **kw)
    cfg["species"]["recombination_rate"] = {"map": str(genetic_map)}
    path = tmp_path / "cfg2.yaml"
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return cfg, path


def test_a_genetic_map_file_is_accepted(run_snakemake, big, tmp_path):
    _cfg, path = map_cfg(tmp_path, big, write_map(tmp_path / "map.tsv"))
    res, out = dry(run_snakemake, path)
    assert res.returncode == 0, out
    assert "phasing_run" in out


def test_a_malformed_genetic_map_is_refused_with_every_problem_listed(run_snakemake, big, tmp_path):
    rows = ["chr1\t1\t0", "chr1\t60000\t0.06", "chr1\t50000\t0.1",  # positions decrease
            "chr2\t1\t0", "chr2\t50000\t0.05", "chr2\t100000\t0.01"]  # cM decrease; chr3 absent
    _cfg, path = map_cfg(tmp_path, big, write_map(tmp_path / "map.tsv", rows=rows))
    res, out = dry(run_snakemake, path)
    assert res.returncode != 0
    assert "positions decrease on chr1" in out and "cM decrease on chr2" in out
    assert "lacks phased chromosome(s): chr3" in out


def test_a_genetic_map_needs_only_the_chromosomes_phased(run_snakemake, big, tmp_path):
    genetic_map = write_map(tmp_path / "map.tsv", chroms=("chr1", "chr2"))
    _cfg, path = map_cfg(tmp_path, big, genetic_map, params={"h12": {"chromosomes": ["chr1", "chr2"]}})
    res, out = dry(run_snakemake, path)
    assert res.returncode == 0, out


# ---- phased stage through the workflow -------------------------------------------
MISSING_EVERY = 37  # every 37th call of a PASS record is set missing in the unphased raw VCF


@pytest.fixture(scope="module")
def unphased(big, tmp_path_factory):
    """The simulated raw VCF, unphased, with some calls of PASS records set missing:
    (path, the (chrom, pos, sample index) set missing)."""
    vcf, missing, _truth = unphased_copy(big["vcf"], tmp_path_factory.mktemp("unphased"), MISSING_EVERY)
    return vcf, missing


@pytest.fixture(scope="module")
def phased_run(run_snakemake, big, unphased, tmp_path_factory):
    tmp = tmp_path_factory.mktemp("phasing_run")
    cfg, _ = make_cfg(tmp, big, analyses=("phasing", "h12", "xpehh"), dashboard=True)
    cfg["input"]["vcf"]["files"] = [str(unphased[0])]
    path = tmp / "cfg2.yaml"
    path.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(path)
    assert res.returncode == 0, res.stdout + res.stderr
    stages = Path(cfg["paths"]["scratch"]) / cfg["dataset"]["name"] / "stages"
    return cfg, stages


def test_h12_runs_from_the_phased_stage_although_the_raw_vcf_is_unphased(phased_run):
    cfg, stages = phased_run
    h12 = Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "selection" / "h12"
    for g in ("popA", "popB", "popC"):
        assert (h12 / f"{g}.h12.tsv").stat().st_size > 0
        # its group stage is derived from the phased stage, not from the raw VCF's
        assert list((stages / "phased" / "group" / g).glob("*/chr1.bcf")), g


def test_xpehh_runs_from_the_phased_stage(phased_run):
    cfg, stages = phased_run
    xpehh = Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "selection" / "xpehh"
    tables = sorted(xpehh.glob("*.tsv"))
    assert tables and all(t.stat().st_size > 0 for t in tables)
    assert list((stages / "phased" / "profile").glob("*/chr1.zarr"))


def test_the_phased_stage_keeps_the_sites_of_the_raw_biallelic_stage(phased_run):
    _cfg, stages = phased_run
    for chrom in CHROMS:
        phased = gts(stages / "phased" / f"{chrom}.bcf")
        assert list(phased) == list(gts(stages / "biallelic" / f"{chrom}.bcf")), chrom
        assert all("|" in gt for calls in phased.values() for gt in calls)


def test_calls_missing_in_the_raw_vcf_stay_missing_in_the_phased_stage(phased_run, unphased):
    _cfg, stages = phased_run
    _vcf, missing = unphased
    checked = 0
    for chrom in CHROMS:
        for pos, calls in gts(stages / "phased" / f"{chrom}.bcf").items():
            for i, gt in enumerate(calls):
                if (chrom, pos, i) in missing:
                    assert gt == ".|.", (chrom, pos, i)
                    checked += 1
                else:
                    assert "." not in gt, (chrom, pos, i, gt)
    assert checked > 50


def test_the_run_summary_counts_samples_sites_and_restored_calls(phased_run, unphased):
    _cfg, stages = phased_run
    _vcf, missing = unphased
    for chrom in CHROMS:
        row = read_tsv(stages / "phased" / f"{chrom}.summary.tsv")[0]
        sites = gts(stages / "biallelic" / f"{chrom}.bcf")
        assert (row["chrom"], int(row["samples"]), int(row["sites"])) == (chrom, 60, len(sites))
        restored = sum(1 for c, p, _i in missing if c == chrom and p in sites)
        assert int(row["missing_restored"]) == restored
        assert int(row["threads"]) == 1 and row["map"] == "constant rate 1e-08"


def test_the_run_summary_table_has_one_row_per_phased_chromosome(phased_run, unphased):
    cfg, stages = phased_run
    _vcf, missing = unphased
    rows = read_tsv(Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "prep" / "phasing" / "summary.tsv")
    assert [r["chrom"] for r in rows] == list(CHROMS)
    assert list(rows[0]) == ["chrom", "samples", "sites", "missing_restored", "map", "seed", "threads",
                             "seconds", "seed_disagreement"]
    for r in rows:
        sites = gts(stages / "biallelic" / f"{r['chrom']}.bcf")
        assert (int(r["samples"]), int(r["sites"])) == (60, len(sites))
        assert int(r["missing_restored"]) == sum(1 for c, p, _i in missing if c == r["chrom"] and p in sites)
        assert (r["map"], r["threads"], r["seed_disagreement"]) == ("constant rate 1e-08", "1", "")
        assert float(r["seconds"]) >= 0
    assert len({r["seed"] for r in rows}) == len(CHROMS)  # one seed per chromosome


def _page(cfg):
    return (Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "dashboard.html").read_text()


def test_the_dashboard_shows_phasing_first_in_the_selection_section(phased_run):
    cfg, _stages = phased_run
    page = _page(cfg)
    assert entry_order(page, "selection") == ["phasing", "h12", "xpehh"]
    entry = entry_html(page, "phasing")
    assert "prep/phasing/summary.tsv" in entry and "seed_disagreement" in entry
    params = entry.split("Parameters used", 1)[1]
    assert all(f"<td>{k}</td>" in params for k in ("threads", "ne", "pbwt_mac", "seed_check"))


def test_the_dashboard_names_the_phased_stage_as_haplotype_source(phased_run):
    cfg, _stages = phased_run
    page = _page(cfg)
    assert overview_value(page, "Haplotype source") == "phased stage (Moira's phasing)"
    for analysis in ("h12", "xpehh"):
        assert notes(page, analysis)[0] == "Haplotypes from: phased stage (Moira's phasing)", analysis


def test_the_input_check_rows_about_the_raw_vcf_phase_are_named_so(phased_run):
    cfg, _stages = phased_run
    page = _page(cfg)
    assert overview_value(page, "Raw VCF phase: declared") == "false"
    assert overview_value(page, "Raw VCF phase: observed") == "unphased"
    assert "Phasing: declared" not in page


def test_the_dashboard_notes_that_phasing_overrides_a_raw_vcf_declared_phased(run_snakemake, big, tmp_path):
    cfg, path = make_cfg(tmp_path, big, analyses=("phasing", "h12"), dashboard=True)
    cfg["input"]["vcf"]["phased"] = True
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    res = run_snakemake(path)
    assert res.returncode == 0, res.stdout + res.stderr
    page = _page(cfg)
    assert overview_value(page, "Haplotype source") == "phased stage (Moira's phasing)"
    first = notes(page, "h12")[0]
    assert first.startswith("Haplotypes from: phased stage (Moira's phasing)")
    assert "declared phased, is not used" in first


def test_a_site_lost_by_shapeit5_fails_the_run(run_snakemake, big, unphased, tmp_path, monkeypatch):
    cfg, _ = make_cfg(tmp_path, big, analyses=("phasing", "h12"))
    cfg["input"]["vcf"]["files"] = [str(unphased[0])]
    path = tmp_path / "cfg2.yaml"
    path.write_text(yaml.safe_dump(cfg))
    monkeypatch.setenv("FAKE_SHAPEIT5_DROP_LAST", "1")
    res = run_snakemake(path, "--keep-going")
    assert res.returncode != 0
    log = Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "logs" / "phasing_run.chr1.log"
    assert "sites before phasing" in log.read_text()


def test_the_phasing_reads_a_genetic_map_file(run_snakemake, big, unphased, tmp_path):
    rows = [f"{c}\t{p}\t{cm}" for c in CHROMS for p, cm in ((1, 0), (40_000, 0.5), (100_000, 3.25))]
    genetic_map = write_map(tmp_path / "map.tsv", rows=rows)
    cfg, _ = map_cfg(tmp_path, big, genetic_map)
    cfg["input"]["vcf"]["files"] = [str(unphased[0])]
    path = tmp_path / "cfg3.yaml"
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    res = run_snakemake(path)
    assert res.returncode == 0, res.stdout + res.stderr
    stages = Path(cfg["paths"]["scratch"]) / cfg["dataset"]["name"] / "stages"
    logs = Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "logs"
    for chrom in CHROMS:
        assert read_tsv(stages / "phased" / f"{chrom}.summary.tsv")[0]["map"] == f"genetic map file {genetic_map}"
        # phase_common got that chromosome's points of the file, and only them
        log = (logs / f"phasing_run.{chrom}.shapeit5.log").read_text()
        assert f"genetic map: {chrom}:1=0 {chrom}:40000=0.5 {chrom}:100000=3.25\n" in log
    h12 = Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "selection" / "h12"
    assert (h12 / "popA.h12.tsv").stat().st_size > 0


def test_the_seed_check_reports_a_disagreement_per_chromosome_and_leaves_no_second_stage(
        run_snakemake, big, unphased, tmp_path):
    cfg, _ = make_cfg(tmp_path, big, params={"phasing": {"seed_check": True}})
    cfg["input"]["vcf"]["files"] = [str(unphased[0])]
    path = tmp_path / "cfg2.yaml"
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    res = run_snakemake(path)
    assert res.returncode == 0, res.stdout + res.stderr
    out = Path(cfg["paths"]["results"]) / cfg["dataset"]["name"]
    stages = Path(cfg["paths"]["scratch"]) / cfg["dataset"]["name"] / "stages" / "phased"
    rows = read_tsv(out / "prep" / "phasing" / "summary.tsv")
    assert [r["chrom"] for r in rows] == list(CHROMS)
    for r in rows:
        # the stand-in draws each phase from the seed: two seeds disagree about half the time
        assert 0.3 < float(r["seed_disagreement"]) < 0.7, r
        # run 2: another seed than run 1 (the phased stage's), the same map and threads
        run1 = (out / "logs" / f"phasing_run.{r['chrom']}.shapeit5.log").read_text()
        run2 = (out / "logs" / f"phasing_run.{r['chrom']}.shapeit5.seed_check.log").read_text()
        seed1, seed2 = (re.search(r"--seed (\d+)", log).group(1) for log in (run1, run2))
        assert seed1 == r["seed"] and seed2 != seed1
        assert "--thread 1 " in run2
        assert run2.split("genetic map: ")[1] == run1.split("genetic map: ")[1]
    files = {p.name for p in stages.iterdir() if p.is_file()}
    assert files == {f"{c}{ext}" for c in CHROMS for ext in (".bcf", ".bcf.csi", ".summary.tsv")}


# ---- switch_error validation ----------------------------------------------------------
def test_switch_error_validation_measures_the_phased_stage_without_failing(phased_run, run_snakemake, big,
                                                                           tmp_path):
    cfg, stages = phased_run
    out = Path(cfg["paths"]["results"]) / cfg["dataset"]["name"]
    itself = tmp_path / "itself.vcf.gz"  # the phased stage as its own reference: no switch
    sh(f"bcftools concat -Oz -o {itself} " + " ".join(str(stages / "phased" / f"{c}.bcf") for c in CHROMS))
    strangers = tmp_path / "strangers.vcf.gz"  # no sample in common
    sh(f"bcftools query -l {big['vcf']} | sed 's/^/other_/' > {tmp_path / 'names'} && "
       f"bcftools reheader -s {tmp_path / 'names'} -o {strangers} {big['vcf']}")
    manifest = tmp_path / "manifest.yaml"
    manifest.write_text(yaml.safe_dump({"references": [
        {"analysis": "phasing", "class": "B", "kind": "switch_error", "reference": str(r)}
        for r in (big["vcf"], itself, strangers)]}))
    cfg = {**cfg, "validation": {"manifest": str(manifest)}}
    path = tmp_path / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(path, "validate", "--forcerun", "validate")
    assert res.returncode == 0, res.stdout + res.stderr
    rows = read_tsv(out / "validation" / "report.tsv")
    assert [(r["analysis"], r["class"]) for r in rows] == [("phasing", "B")] * 7
    true_rows, itself_rows, stranger_rows = rows[:3], rows[3:6], rows[6:]
    for chrom, r in zip(CHROMS, true_rows, strict=True):
        # the stand-in draws each phase from the seed: about half the true phases switch
        assert r["status"] == "measured" and r["chrom"] == chrom, r
        assert 0.3 < float(r["max_difference"]) < 0.7, r
        assert "60 shared samples" in r["detail"], r
    assert all(r["status"] == "measured" and float(r["max_difference"]) == 0 for r in itself_rows)
    assert stranger_rows[0]["status"] == "warn" and "no sample shared" in stranger_rows[0]["detail"]
