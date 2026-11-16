"""XP-EHH and windowed Fst/Dxy through the workflow on the synthetic dataset
(phased), against independent computations from the raw VCF and the global
callable mask."""
import gzip
from pathlib import Path

import numpy as np
import pytest
import yaml

from moira.mask import load_bool_array, mask_bed
from moira.tables import read_tsv

CONTRASTS = ("popA_vs_popB", "popA_vs_popC", "popB_vs_popC")
WINDOW, STEP = 60, 30  # SNPs (a few hundred kept sites per contrast and 100 kb chromosome)
LENGTH = 100_000


def make_cfg(tmp_path, dataset, analyses=("xpehh", "windowed_fst_dxy"), phased=True, **extra):
    cfg = yaml.safe_load(dataset["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["input"]["vcf"]["phased"] = phased
    cfg["analyses"] = list(analyses)
    cfg["params"] = {"windowed_fst_dxy": {"window_snps": WINDOW, "step_snps": STEP}}
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    cfg["dashboard"] = False
    cfg.update(extra)
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return cfg, path


def results(cfg) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "selection"


@pytest.fixture(scope="module")
def full(run_snakemake, synthetic, tmp_path_factory):
    cfg, path = make_cfg(tmp_path_factory.mktemp("scans"), synthetic)
    res = run_snakemake(path)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg, results(cfg)


def _calls(fields: list[str], idx: list[int]) -> np.ndarray:
    gts = [fields[i].split(":")[0] for i in idx]
    return np.array([[-1 if x == "." else int(x) for x in (g[0], g[2])] for g in gts])


def raw_sites(cfg, dataset, contrast: str) -> dict[str, list]:
    """Per chromosome: (pos, genotypes of A, genotypes of B) of the PASS biallelic
    SNPs on the global mask; genotypes as (allele, allele) with -1 missing."""
    a, b = contrast.split("_vs_")
    meta = [line.split("\t") for line in dataset["metadata"].read_text().splitlines()[1:]]
    members = {g: {m[0] for m in meta if m[1] == g} for g in (a, b)}
    masks = {c: load_bool_array(mask_bed(cfg, "global", c), LENGTH, c) for c in cfg["genome"]["chromosomes"]}
    out: dict[str, list] = {c: [] for c in masks}
    with gzip.open(dataset["vcf"], "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                cols = {g: [i for i, n in enumerate(f) if n in members[g]] for g in (a, b)}
                continue
            if f[6] not in ("PASS", ".") or len(f[3]) != 1 or len(f[4]) != 1 or f[4] in (".", "*"):
                continue
            if not masks[f[0]][int(f[1]) - 1]:
                continue
            out[f[0]].append((int(f[1]), _calls(f, cols[a]), _calls(f, cols[b])))
    return out, masks


def test_xpehh_matches_an_independent_computation(full, synthetic):
    import allel2

    cfg, out = full
    for contrast in CONTRASTS:
        sites, _ = raw_sites(cfg, synthetic, contrast)
        expected_raw = {}
        for chrom, rows in sites.items():
            pos = np.array([r[0] for r in rows])
            h_a = np.array([r[1].ravel() for r in rows])
            h_b = np.array([r[2].ravel() for r in rows])
            n = h_a.shape[1] + h_b.shape[1]
            alt = h_a.sum(axis=1) + h_b.sum(axis=1)
            keep = (h_a >= 0).all(axis=1) & (h_b >= 0).all(axis=1) & (np.minimum(alt, n - alt) > int(0.05 * n))
            score = allel2.xpehh(h_a[keep], h_b[keep], pos[keep], min_ehh=0.05, include_edges=True,
                                 gap_scale=None, max_gap=None, use_threads=False)
            expected_raw[chrom] = (pos[keep], score)
        rows = read_tsv(out / "xpehh" / f"{contrast}.xpehh.tsv")
        assert [(r["chrom"], int(r["pos"])) for r in rows] == [
            (c, int(p)) for c, (ps, _s) in expected_raw.items() for p in ps]
        raw = np.concatenate([s for _p, s in expected_raw.values()])
        got_raw = np.array([float(r["xpehh_raw"]) if r["xpehh_raw"] != "" else np.nan for r in rows])
        assert np.allclose(got_raw, raw, equal_nan=True)
        finite = raw[np.isfinite(raw)]
        std = (raw - finite.mean()) / finite.std()
        got_std = np.array([float(r["xpehh"]) if r["xpehh"] != "" else np.nan for r in rows])
        assert np.allclose(got_std, std, equal_nan=True)


def test_windowed_fst_and_dxy_match_an_independent_computation(full, synthetic):
    import allel2

    cfg, out = full
    for contrast in CONTRASTS:
        sites, masks = raw_sites(cfg, synthetic, contrast)
        expected = []
        for chrom, rows in sites.items():
            pos = np.array([r[0] for r in rows])
            ac_a = np.array([[(r[1] == 0).sum(), (r[1] == 1).sum()] for r in rows])
            ac_b = np.array([[(r[2] == 0).sum(), (r[2] == 1).sum()] for r in rows])
            ac = ac_a + ac_b
            keep = (ac.min(axis=1) > 0) & (ac.min(axis=1) / ac.sum(axis=1) > 0.01)
            pos, ac_a, ac_b = pos[keep], ac_a[keep], ac_b[keep]
            num, den = allel2.hudson_fst(ac_a, ac_b)
            div = allel2.mean_pairwise_difference_between(ac_a, ac_b)
            for lo in range(0, len(pos) - WINDOW + 1, STEP):
                hi = lo + WINDOW
                bases = int(masks[chrom][pos[lo] - 1:pos[hi - 1]].sum())
                expected.append((chrom, pos[lo], pos[hi - 1], num[lo:hi].sum() / den[lo:hi].sum(),
                                 div[lo:hi].sum() / bases))
        rows = read_tsv(out / "windowed_fst_dxy" / f"{contrast}.windowed_fst_dxy.tsv")
        assert len(rows) == len(expected) > 3
        for r, (chrom, start, end, fst, dxy) in zip(rows, expected):
            assert (r["chrom"], int(r["start"]), int(r["end"])) == (chrom, start, end)
            assert float(r["fst"]) == pytest.approx(fst, rel=1e-9)
            assert float(r["dxy"]) == pytest.approx(dxy, rel=1e-9)


def test_one_genome_wide_figure_per_statistic_and_contrast(full):
    _, out = full
    for contrast in CONTRASTS:
        assert (out / "xpehh" / "figures" / f"xpehh_scan_{contrast}.png").stat().st_size > 0
        for stat in ("fst", "dxy"):
            assert (out / "windowed_fst_dxy" / "figures" / f"windowed_fst_dxy_{stat}_{contrast}.png").stat().st_size > 0


def test_unphased_vcf_skips_xpehh_but_not_the_windowed_scan(run_snakemake, synthetic, tmp_path):
    _, path = make_cfg(tmp_path, synthetic, phased=False)
    res = run_snakemake(path, "-n")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "xpehh needs a phased VCF" in res.stdout + res.stderr
    assert "selection_xpehh_compute" not in res.stdout
    assert "selection_windowed_fst_dxy_compute" in res.stdout


def test_groups_below_the_minimum_size_are_skipped(run_snakemake, synthetic, tmp_path):
    _, path = make_cfg(tmp_path, synthetic, min_group_size=11)
    res = run_snakemake(path, "-n")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "fewer than 2 groups reach the minimum group size" in res.stdout + res.stderr
    assert "selection_xpehh_compute" not in res.stdout
    assert "selection_windowed_fst_dxy_compute" not in res.stdout


def test_region_set_without_mask_and_a_chromosome_left_out(run_snakemake, synthetic, tmp_path):
    """chr3 has no region: no window and no XP-EHH score there, without failing;
    with use_mask false, Dxy's denominator is every base of the window span."""
    regions = {"part": [{"chrom": "chr1", "start": 1, "end": 60_000},
                        {"chrom": "chr2", "start": 20_001, "end": 90_000}]}
    cfg, path = make_cfg(tmp_path, synthetic, regions=regions)
    cfg["params"]["windowed_fst_dxy"].update({"region_set": "part", "use_mask": False})
    cfg["params"]["xpehh"] = {"region_set": "part"}
    path.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(path)
    assert res.returncode == 0, res.stdout + res.stderr
    out = results(cfg)
    windows = read_tsv(out / "windowed_fst_dxy" / "popA_vs_popB.windowed_fst_dxy.tsv")
    assert windows and {r["chrom"] for r in windows} <= {"chr1", "chr2"}
    for r in windows:
        assert int(r["callable_bases"]) == int(r["end"]) - int(r["start"]) + 1
        lo, hi = (1, 60_000) if r["chrom"] == "chr1" else (20_001, 90_000)
        assert lo <= int(r["start"]) and int(r["end"]) <= hi
    scores = read_tsv(out / "xpehh" / "popA_vs_popB.xpehh.tsv")
    assert scores and {r["chrom"] for r in scores} <= {"chr1", "chr2"}
