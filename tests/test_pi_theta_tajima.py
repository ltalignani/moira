"""Pi, Watterson theta and Tajima's D observed through the workflow on the
synthetic dataset, against statistics computed independently here from the raw
VCF genotypes, the callable mask and the Tajima (1989) formulas."""
import gzip
import math
from pathlib import Path

import numpy as np
import pytest
import yaml

from moira.tables import read_tsv

WINDOW = 10_000


def make_cfg(tmp_path, synthetic, **params):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ["pi_theta_tajima"]
    cfg["params"] = {"pi_theta_tajima": {"window_bp": WINDOW, **params}}
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    tmp_path.mkdir(parents=True, exist_ok=True)
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return cfg, p


def results(cfg):
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"]


def table(path):
    return list(read_tsv(path))


def raw_genotypes(synthetic):
    """{chrom: (positions, {sample: [allele, allele] per site})} from the raw VCF."""
    out = {}
    with gzip.open(synthetic["vcf"], "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = f[9:]
                continue
            if f[4] in (".", ""):
                continue  # invariant site
            gts = [x.split(":")[0].replace("|", "/").split("/") for x in f[9:]]
            pos, alleles = out.setdefault(f[0], ([], []))
            pos.append(int(f[1]))
            alleles.append(gts)
    return samples, out


def callable_array(bed_gz, length):
    arr = np.zeros(length + 1, dtype=bool)  # 1-based positions
    with gzip.open(bed_gz, "rt") as fh:
        for line in fh:
            _c, a, b = line.split("\t")[:3]
            arr[int(a) + 1:int(b) + 1] = True
    return arr


def window_stats(sites):
    """sites: list of allele-count lists (one per site, called alleles only)."""
    mpd, seg = 0.0, 0
    for counts in sites:
        n = sum(counts)
        if n < 2:
            continue
        mpd += (n * n - sum(c * c for c in counts)) / (n * (n - 1))
        seg += sum(1 for c in counts if c > 0) > 1
    return mpd, seg


def tajima(mpd, s, n):
    a1 = sum(1 / i for i in range(1, n))
    a2 = sum(1 / i ** 2 for i in range(1, n))
    b1, b2 = (n + 1) / (3 * (n - 1)), 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1, c2 = b1 - 1 / a1, b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
    e1, e2 = c1 / a1, c2 / (a1 ** 2 + a2)
    return (mpd - s / a1) / math.sqrt(e1 * s + e2 * s * (s - 1))


@pytest.fixture(scope="module")
def div(run_snakemake, synthetic, tmp_path_factory):
    cfg, p = make_cfg(tmp_path_factory.mktemp("div"), synthetic)
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg, res


def test_window_statistics_match_an_independent_computation(div, synthetic):
    cfg, _res = div
    meta = {r["code"]: r["population"] for r in read_tsv(synthetic["metadata"])}
    samples, geno = raw_genotypes(synthetic)
    fai = Path(str(synthetic["reference"]) + ".fai").read_text().splitlines()
    lengths = {l.split("\t")[0]: int(l.split("\t")[1]) for l in fai}
    for group in ("popA", "popC"):
        cols = [i for i, s in enumerate(samples) if meta[s] == group]
        rows = table(results(cfg) / "diversity" / "pi_theta_tajima" / f"{group}.windows.tsv")
        assert {r["chrom"] for r in rows} == {"chr1", "chr2", "chr3"}
        for chrom in ("chr1", "chr2", "chr3"):
            ok = callable_array(results(cfg) / "prep" / "mask" / "groups" / group / f"{chrom}.callable.bed.gz",
                                lengths[chrom])
            pos, alleles = geno[chrom]
            # number of sampled chromosomes: the largest over the chromosome's callable variants
            n = max(sum(1 for i in cols for a in gts[i] if a != ".")
                    for p_, gts in zip(pos, alleles) if ok[p_])
            for r in (r for r in rows if r["chrom"] == chrom):
                start, end = int(r["start"]), int(r["end"])
                n_bases = int(ok[start:end + 1].sum())
                assert int(r["n_bases"]) == n_bases == WINDOW  # windows hold WINDOW callable bases
                sites = []
                for p_, gts in zip(pos, alleles):
                    if start <= p_ <= end and ok[p_]:
                        called = [a for i in cols for a in gts[i] if a != "."]
                        sites.append([called.count(x) for x in set(called)])
                mpd, s = window_stats(sites)
                assert float(r["pi"]) == pytest.approx(mpd / n_bases, rel=1e-9)
                assert float(r["theta"]) == pytest.approx(s / sum(1 / i for i in range(1, n)) / n_bases, rel=1e-9)
                if s >= 3:
                    assert float(r["tajima_d"]) == pytest.approx(tajima(mpd, s, n), rel=1e-6)


def test_diversity_agrees_with_the_simulated_demography(div):
    cfg, _res = div
    mu = 2e-8  # synthetic dataset: pi = 2 mu E[T2], within-population sizes 8000/12000/6000, split 6000 gen, ancestor 10000
    expected = {}
    for g, n in (("popA", 8000), ("popB", 12000), ("popC", 6000)):
        stay = math.exp(-6000 / (2 * n))
        expected[g] = 2 * mu * (2 * n * (1 - stay) + stay * (6000 + 20000))
    for g, e in expected.items():
        rows = table(results(cfg) / "diversity" / "pi_theta_tajima" / f"{g}.windows.tsv")
        pi = np.mean([float(r["pi"]) for r in rows])
        assert 0.5 * e < pi < 2 * e, (g, pi, e)
        # constant sizes since the split: close to neutral expectations, theta near pi and D near 0
        theta = np.mean([float(r["theta"]) for r in rows])
        assert 0.7 < theta / pi < 1.3, (g, theta, pi)
        d = np.mean([float(r["tajima_d"]) for r in rows if r["tajima_d"]])
        assert -1 < d < 1, (g, d)


def test_boxplots_per_statistic(div):
    cfg, _res = div
    figs = results(cfg) / "diversity" / "pi_theta_tajima" / "figures"
    for stat in ("pi", "theta", "tajima_d"):
        for ext in ("png", "csv"):
            assert (figs / f"pi_theta_tajima_{stat}.{ext}").stat().st_size > 0


def test_small_groups_are_computed_with_a_warning(run_snakemake, synthetic, tmp_path):
    _cfg, p = make_cfg(tmp_path, synthetic)
    raw = yaml.safe_load(p.read_text())
    raw["min_group_size"] = 20
    p.write_text(yaml.safe_dump(raw))
    res = run_snakemake(p, "--dry-run")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "pi_theta_tajima: group 'popA' has 10 samples (< 20); results are computed" in res.stdout + res.stderr


def test_a_chromosome_without_variants_gives_zero_diversity(tmp_path):
    import subprocess

    from moira.pi_theta_tajima import compute
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "A" * 300 + "\n")
    (tmp_path / "ref.fa.fai").write_text("c1\t300\t4\t300\t301\n")
    vcf = tmp_path / "empty.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=c1,length=300>\n"
                   "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"n\">\n"
                   "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"c\">\n"
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    bcf = tmp_path / "empty.bcf"
    subprocess.run(["bcftools", "view", "-Ob", "-o", str(bcf), str(vcf)], check=True)
    out = tmp_path / "out.tsv"
    compute({"input": {"reference": str(ref)}, "params": {"pi_theta_tajima": {"window_bp": 100}}},
            "c1", bcf, None, out)
    rows = table(out)
    assert len(rows) == 3
    assert all(float(r["pi"]) == 0 and float(r["theta"]) == 0 and r["tajima_d"] == "" for r in rows)
    assert [int(r["n_bases"]) for r in rows] == [100, 100, 100]


def test_without_mask_a_warning_is_given_and_chromosome_length_is_the_denominator(run_snakemake, synthetic, tmp_path):
    cfg, p = make_cfg(tmp_path, synthetic, use_mask=False)
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "pi_theta_tajima: no callable mask" in res.stdout + res.stderr
    rows = table(results(cfg) / "diversity" / "pi_theta_tajima" / "popB.windows.tsv")
    assert rows and all(int(r["end"]) - int(r["start"]) + 1 == WINDOW == int(r["n_bases"]) for r in rows)
