"""Hudson Fst with block-jackknife standard errors, observed through the
workflow on the synthetic dataset, against an independent computation from the
raw VCF and against the simulated demography."""
import csv
import gzip
import math
from pathlib import Path

import numpy as np
import pytest
import yaml

BLOCK = 50
GROUPS = ("popA", "popB", "popC")


def make_cfg(tmp_path, synthetic, **extra):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ["fst"]
    cfg["params"] = {"fst": {"block_variants": BLOCK}}
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    cfg.update(extra)
    tmp_path.mkdir(parents=True, exist_ok=True)
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return cfg, p


def fst_dir(cfg):
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "diversity" / "fst"


def matrix(path):
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    return {r["group"]: {k: v for k, v in r.items() if k != "group"} for r in rows}


@pytest.fixture(scope="module")
def fst(run_snakemake, synthetic, tmp_path_factory):
    cfg, p = make_cfg(tmp_path_factory.mktemp("fst"), synthetic)
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg


# ---- independent computation ----------------------------------------------------------------
def callable_positions(bed_gz):
    ok = set()
    with gzip.open(bed_gz, "rt") as fh:
        for line in fh:
            _c, a, b = line.split("\t")[:3]
            ok.update(range(int(a) + 1, int(b) + 1))
    return ok


def biallelic_counts(synthetic, cfg):
    """Per group, alternate and total allele counts at callable biallelic SNPs (all chromosomes)."""
    meta = {r["code"]: r["population"] for r in csv.DictReader(open(synthetic["metadata"]), delimiter="\t")}
    mask_dir = Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "prep" / "mask" / "global"
    ok = {c: callable_positions(mask_dir / f"{c}.callable.bed.gz") for c in ("chr1", "chr2", "chr3")}
    counts = {g: [] for g in GROUPS}
    with gzip.open(synthetic["vcf"], "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = f[9:]
                continue
            if f[4] in (".", "") or "," in f[4] or int(f[1]) not in ok[f[0]]:
                continue
            per = {g: [0, 0] for g in GROUPS}
            for s, x in zip(samples, f[9:]):
                for a in x.split(":")[0].replace("|", "/").split("/"):
                    if a != ".":
                        per[meta[s]][0] += a == "1"
                        per[meta[s]][1] += 1
            for g in GROUPS:
                counts[g].append(per[g])
    return {g: np.array(v) for g, v in counts.items()}


def hudson_blockwise(c1, c2, blen):
    alt1, n1 = c1[:, 0].astype(float), c1[:, 1].astype(float)
    alt2, n2 = c2[:, 0].astype(float), c2[:, 1].astype(float)
    seg = (alt1 > 0) & (alt1 < n1) & (alt2 > 0) & (alt2 < n2)  # segregating in both groups
    alt1, n1, alt2, n2 = alt1[seg], n1[seg], alt2[seg], n2[seg]
    w1 = 2 * alt1 * (n1 - alt1) / (n1 * (n1 - 1))
    w2 = 2 * alt2 * (n2 - alt2) / (n2 * (n2 - 1))
    between = (alt1 * (n2 - alt2) + (n1 - alt1) * alt2) / (n1 * n2)
    num, den = between - (w1 + w2) / 2, between
    fst = num.sum() / den.sum()
    nb = len(num) // blen  # complete blocks only
    bn = np.array([num[i * blen:(i + 1) * blen].sum() for i in range(nb)])
    bd = np.array([den[i * blen:(i + 1) * blen].sum() for i in range(nb)])
    vj = np.array([(bn.sum() - bn[i]) / (bd.sum() - bd[i]) for i in range(nb)])
    se = math.sqrt((nb - 1) / nb * ((vj - vj.mean()) ** 2).sum())
    return fst, se


# ---- tests --------------------------------------------------------------------------------------
def test_fst_and_standard_error_match_an_independent_computation(fst, synthetic):
    counts = biallelic_counts(synthetic, fst)
    f, se, z = (matrix(fst_dir(fst) / n) for n in ("fst.tsv", "fst_se.tsv", "fst_zscore.tsv"))
    for a in GROUPS:
        for b in GROUPS:
            if a == b:
                assert f[a][b] == ""
                continue
            want_f, want_se = hudson_blockwise(counts[a], counts[b], BLOCK)
            assert float(f[a][b]) == pytest.approx(want_f, rel=1e-9)
            assert float(se[a][b]) == pytest.approx(want_se, rel=1e-9)
            assert float(z[a][b]) == pytest.approx(want_f / want_se, rel=1e-9)


def test_fst_follows_the_simulated_demography(fst):
    f = matrix(fst_dir(fst) / "fst.tsv")
    # Hudson Fst = 1 - Tw/Tb; within-group sizes 8000 (A), 12000 (B), 6000 (C), split 6000 gen, ancestor 10000
    tw = {}
    for g, n in (("popA", 8000), ("popB", 12000), ("popC", 6000)):
        stay = math.exp(-6000 / (2 * n))
        tw[g] = 2 * n * (1 - stay) + stay * 26000
    for a, b in (("popA", "popB"), ("popA", "popC"), ("popB", "popC")):
        expected = 1 - (tw[a] + tw[b]) / 2 / 26000
        assert 0.5 * expected < float(f[a][b]) < 2 * expected, (a, b, f[a][b], expected)
    assert float(f["popA"]["popC"]) > float(f["popA"]["popB"])


def test_standard_errors_are_estimated_not_constant(fst):
    se = matrix(fst_dir(fst) / "fst_se.tsv")
    z = matrix(fst_dir(fst) / "fst_zscore.tsv")
    ses = {float(se[a][b]) for a in GROUPS for b in GROUPS if a < b}
    zs = {round(float(z[a][b]), 6) for a in GROUPS for b in GROUPS if a < b}
    assert len(ses) == 3 and len(zs) == 3 and all(s > 0 for s in ses)


def test_pairs_table_and_heatmap(fst):
    pairs = list(csv.DictReader(open(fst_dir(fst) / "fst_pairs.tsv"), delimiter="\t"))
    assert {(r["group1"], r["group2"]) for r in pairs} == {("popA", "popB"), ("popA", "popC"), ("popB", "popC")}
    assert all(int(r["n_variants"]) > 0 and int(r["n_blocks"]) > 1 for r in pairs)
    for ext in ("png", "csv"):
        assert (fst_dir(fst) / "figures" / f"fst_heatmap.{ext}").stat().st_size > 0
    header = (fst_dir(fst) / "figures" / "fst_heatmap.csv").read_text().splitlines()[0].split(",")
    assert {"fst", "se", "z"} <= set(header)


def test_reading_by_blocks_gives_the_same_counts(fst):
    from moira.fst import allele_counts
    scratch = Path(fst["paths"]["scratch"]) / fst["dataset"]["name"]
    chroms = ["chr1", "chr2", "chr3"]
    zarrs = [scratch / "stages" / "profile" / "fst" / f"{c}.zarr" for c in chroms]
    samples = Path(fst["paths"]["results"]) / fst["dataset"]["name"] / "prep" / "input_check" / "samples.tsv"
    whole = allele_counts(fst, zarrs, chroms, samples, ("popA", "popB"))
    small = allele_counts(fst, zarrs, chroms, samples, ("popA", "popB"), block=7)
    assert len(whole[0]) > 7
    assert (whole[0] == small[0]).all() and (whole[1] == small[1]).all()


def test_small_groups_are_skipped_with_a_message(run_snakemake, synthetic, tmp_path):
    lines = Path(synthetic["metadata"]).read_text().splitlines()[1:]
    popc = [l.split("\t")[0] for l in lines if l.split("\t")[1] == "popC"]
    excl = tmp_path / "exclude.txt"
    tmp_path.mkdir(parents=True, exist_ok=True)
    excl.write_text("".join(c + "\n" for c in popc[5:]))  # popC keeps 5 samples, below the minimum of 8
    raw = yaml.safe_load(synthetic["config"].read_text())
    raw["input"]["metadata"]["exclude"] = str(excl)
    cfg, p = make_cfg(tmp_path, synthetic, input=raw["input"])
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "fst: group 'popC' has 5 samples (< 8); skipped" in res.stdout + res.stderr
    f = matrix(fst_dir(cfg) / "fst.tsv")
    assert set(f) == {"popA", "popB"}
