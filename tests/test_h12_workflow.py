"""H12 through the workflow on the synthetic dataset (phased), against an
independent computation from the raw VCF and the group callable masks."""
import gzip
from pathlib import Path

import numpy as np
import pytest
import yaml

from moira.mask import load_bool_array, mask_bed
from moira.tables import read_tsv

GROUPS = ("popA", "popB", "popC")
WINDOW = 50  # SNPs (about 300 kept sites per group and 100 kb chromosome)
LENGTH = 100_000


def make_cfg(tmp_path, dataset, phased=True, **extra):
    cfg = yaml.safe_load(dataset["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["input"]["vcf"]["phased"] = phased
    cfg["analyses"] = ["h12"]
    cfg["params"] = {"h12": {"window_snps": WINDOW}}
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    cfg["dashboard"] = False
    cfg.update(extra)
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return cfg, path


def out_dir(cfg) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "selection" / "h12"


@pytest.fixture(scope="module")
def full(run_snakemake, synthetic, tmp_path_factory):
    cfg, path = make_cfg(tmp_path_factory.mktemp("h12"), synthetic)
    res = run_snakemake(path)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg, out_dir(cfg)


def expected_windows(cfg, vcf: Path, group: str, members: list[str]) -> list[tuple]:
    """(chrom, start, end, h12) recomputed from the raw VCF: PASS biallelic SNPs on
    the group mask, complete in the group with MAF >= 0.01, windows of WINDOW."""
    import allel2

    masks = {c: load_bool_array(mask_bed(cfg, group, c), LENGTH, c) for c in cfg["genome"]["chromosomes"]}
    sites: dict[str, list] = {c: [] for c in masks}
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                cols = [i for i, n in enumerate(f) if n in members]
                continue
            if f[6] not in ("PASS", ".") or len(f[3]) != 1 or len(f[4]) != 1 or f[4] in (".", "*"):
                continue
            if not masks[f[0]][int(f[1]) - 1]:
                continue
            gts = [f[i].split(":")[0] for i in cols]
            if any("." in g for g in gts):
                continue
            hap = [int(a) for g in gts for a in (g[0], g[2])]
            alt = sum(hap)
            if min(alt, len(hap) - alt) / len(hap) >= 0.01:
                sites[f[0]].append((int(f[1]), hap))
    out = []
    for chrom, rows in sites.items():
        for lo in range(0, len(rows) - WINDOW + 1, WINDOW):
            w = rows[lo:lo + WINDOW]
            h = np.array([r[1] for r in w])
            out.append((chrom, w[0][0], w[-1][0], allel2.garud_h(h)[1]))
    return out


def test_h12_matches_an_independent_computation(full, synthetic):
    cfg, out = full
    meta = [line.split("\t") for line in synthetic["metadata"].read_text().splitlines()[1:]]
    for g in GROUPS:
        rows = read_tsv(out / f"{g}.h12.tsv")
        assert list(rows[0]) == ["group", "chrom", "start", "end", "snp_count", "h1", "h12", "h123", "h1_2"]
        assert all(int(r["snp_count"]) == WINDOW for r in rows)
        expected = expected_windows(cfg, synthetic["vcf"], g, [m[0] for m in meta if m[1] == g])
        assert len(rows) == len(expected) > 3
        for r, (chrom, start, end, h12) in zip(rows, expected):
            assert (r["chrom"], int(r["start"]), int(r["end"])) == (chrom, start, end)
            assert float(r["h12"]) == pytest.approx(h12, rel=1e-9)
            assert float(r["h1"]) <= float(r["h12"]) <= float(r["h123"]) <= 1


def test_one_genome_wide_figure_per_group(full):
    _, out = full
    for g in GROUPS:
        assert (out / "figures" / f"h12_scan_{g}.png").stat().st_size > 0


def test_unphased_vcf_skips_the_analysis_with_a_message(run_snakemake, synthetic, tmp_path):
    _, path = make_cfg(tmp_path, synthetic, phased=False)
    res = run_snakemake(path, "-n")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "h12 needs a phased VCF" in res.stdout + res.stderr
    assert "selection_h12" not in res.stdout


def test_groups_below_the_minimum_size_are_skipped(run_snakemake, synthetic, tmp_path):
    _, path = make_cfg(tmp_path, synthetic, min_group_size=11)
    res = run_snakemake(path, "-n")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "h12" in res.stdout + res.stderr and "skip" in (res.stdout + res.stderr).lower()
    assert "selection_h12_scan" not in res.stdout
