"""BayPass through the workflow on the synthetic dataset with the real binary,
named by the MOIRA_BAYPASS environment variable (a path or a command on the
PATH); skipped otherwise. MCMC shortened, one thread (reproducible)."""
import os
import shutil
from pathlib import Path

import pytest
import yaml

from moira.tables import read_tsv

BINARY = shutil.which(os.environ.get("MOIRA_BAYPASS", ""))
pytestmark = pytest.mark.skipif(BINARY is None, reason="MOIRA_BAYPASS does not name an executable BayPass binary")
GROUPS = ("popA", "popB", "popC")
CONTRASTS = ("popA_vs_popB", "popA_vs_popC", "popB_vs_popC")
INVERSION = {"name": "inv", "chrom": "chr2", "start": 20_000, "end": 60_000}
THIN_BP = 200
SLICE = 300


def make_cfg(tmp_path, dataset, binary=BINARY, regions=None, **params):
    cfg = yaml.safe_load(dataset["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ["baypass"]
    cfg["tools"] = {"baypass": binary}
    cfg["inversions"] = [INVERSION]
    if regions:
        cfg["regions"] = regions
    cfg["params"] = {"baypass": {"threads": 1, "nval": 50, "thin": 2, "burnin": 100, "npilot": 2, "pilotlength": 50,
                                 "omega_thin_bp": THIN_BP, "snps_per_job": SLICE, **params}}
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    cfg["dashboard"] = False
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return cfg, path


def out_dir(cfg) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "selection" / "baypass"


def work_dir(cfg) -> Path:
    return Path(cfg["paths"]["scratch"]) / cfg["dataset"]["name"] / "baypass"


def run(run_snakemake, dataset, tmp_path, *targets, regions=None, **params):
    cfg, path = make_cfg(tmp_path, dataset, regions=regions, **params)
    res = run_snakemake(path, *(str(out_dir(cfg) / t) for t in targets))
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg


@pytest.fixture(scope="module")
def full(run_snakemake, synthetic, tmp_path_factory):
    return run(run_snakemake, synthetic, tmp_path_factory.mktemp("baypass"))


def test_xtx_and_c2_cover_every_kept_snp(full):
    out = out_dir(full)
    xtx = read_tsv(out / "xtx.tsv")
    assert list(xtx[0]) == ["chrom", "pos", "M_P", "SD_P", "M_XtX", "SD_XtX", "XtXst", "log10_pval"]
    assert {r["chrom"] for r in xtx} == {"chr1", "chr2", "chr3"}
    sites = [(r["chrom"], int(r["pos"])) for r in xtx]
    assert sites == sorted(sites) and len(set(sites)) == len(sites)
    for c in CONTRASTS:
        c2 = read_tsv(out / f"{c}.c2.tsv")
        assert {r["contrast"] for r in c2} == {c}
        assert [(r["chrom"], int(r["pos"])) for r in c2] == sites
        assert all(float(r["C2"]) >= 0 for r in c2)


def test_chromosomes_are_cut_into_slices_run_with_the_shared_omega(full):
    work = work_dir(full)
    slices = sorted((work / "runs" / "chr1").glob("s*"))
    assert len(slices) >= 2  # more kept SNPs than one slice
    omega = (Path(full["paths"]["results"]) / full["dataset"]["name"] / "selection" / "baypass"
             / "omega_mat_omega.out").resolve()
    for d in slices:
        command = (d / "slice.log").read_text().splitlines()[0]
        assert f"-omegafile {omega}" in command
        assert "-seed" in command
    seeds = {(d / "slice.log").read_text().split("-seed ")[1].split()[0] for d in slices}
    assert len(seeds) == len(slices)


def test_omega_is_estimated_once_on_thinned_snps_outside_the_inversion(full):
    work = work_dir(full)
    sites = [line.split("\t") for line in (work / "omega" / "omega.pos").read_text().splitlines()]
    assert len(sites) > 50
    previous = {}
    for chrom, pos in sites:
        pos = int(pos)
        assert not (chrom == INVERSION["chrom"] and INVERSION["start"] <= pos <= INVERSION["end"])
        if chrom in previous:
            assert pos - previous[chrom] >= THIN_BP
        previous[chrom] = pos
    omega = read_tsv(out_dir(full) / "omega.tsv")
    assert [r["group"] for r in omega] == list(GROUPS)
    for r in omega:
        for g in GROUPS:
            assert float(r[g]) == pytest.approx(float(next(o for o in omega if o["group"] == g)[r["group"]]))


def test_contrast_matrix_rows(full):
    assert (out_dir(full) / "contrasts.txt").read_text() == "1 -1 0\n1 0 -1\n0 1 -1\n"


def test_figures_are_drawn(full):
    names = [*(f"baypass_xtx_{c}" for c in ("chr1", "chr2", "chr3")), *(f"baypass_c2_{c}" for c in CONTRASTS),
             "baypass_omega"]
    for n in names:
        assert (out_dir(full) / "figures" / f"{n}.png").stat().st_size > 0, n


def test_same_seed_gives_identical_results(full, run_snakemake, synthetic, tmp_path):
    again = run(run_snakemake, synthetic, tmp_path, "xtx.tsv")
    assert (out_dir(again) / "xtx.tsv").read_bytes() == (out_dir(full) / "xtx.tsv").read_bytes()


def test_a_missing_binary_stops_the_run_at_startup(run_snakemake, synthetic, tmp_path):
    _, path = make_cfg(tmp_path, synthetic, binary=str(tmp_path / "no_baypass"))
    res = run_snakemake(path, "-n")
    assert res.returncode != 0
    assert "tools.baypass: binary not found" in res.stdout + res.stderr


def test_a_named_omega_region_set_holds_every_omega_snp(run_snakemake, synthetic, tmp_path):
    free = [{"chrom": "chr1", "start": 1, "end": 50_000}, {"chrom": "chr3", "start": 30_001, "end": 100_000}]
    cfg = run(run_snakemake, synthetic, tmp_path, "omega.tsv", regions={"free": free}, omega_region_set="free")
    sites = [line.split("\t") for line in (work_dir(cfg) / "omega" / "omega.pos").read_text().splitlines()]
    assert len(sites) > 20
    assert {c for c, _p in sites} == {"chr1", "chr3"}
    for chrom, pos in sites:
        assert any(r["chrom"] == chrom and r["start"] <= int(pos) <= r["end"] for r in free)
