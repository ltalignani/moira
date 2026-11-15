"""GONE2 block bootstrap: contiguous blocks of fixed physical size, drawn with
replacement and renumbered as distinct chromosomes, one seeded GONE2 run per
replicate; the point estimate is the median of independent full-data runs and
the interval the bootstrap percentiles 2.5 and 97.5. Small cases by hand, then
the workflow with the stand-in binary."""
import json
import statistics

import pytest
import yaml

from gone2_support import GROUPS, gone2_dir, make_cfg
from moira.gone2 import (
    block_size,
    draw,
    index_blocks,
    percentile_interval,
    replicate_dir,
    run_dir,
    run_g,
    tile_blocks,
    write_replicate,
)
from moira.seeds import derive_seed
from moira.tables import read_tsv


# ---- by hand --------------------------------------------------------------------------------------
def test_blocks_tile_each_interval_and_drop_the_short_remainder():
    blocks = tile_blocks([("chr1", 1, 250), ("chr2", 1, 99)], 100)
    assert [(b["block"], b["chrom"], b["start"], b["end"]) for b in blocks] == [
        (1, "chr1", 1, 100), (2, "chr1", 101, 200)]


def test_default_block_size_is_gone2s_minimum_chromosome_with_a_margin():
    # twice GONE2's largest distance (c = 0.05, 5.27 cM) is shorter than its 20 cM
    # chromosome minimum, so a block spans 21 cM: 21 Mb at 1 cM/Mb
    cfg = {"species": {"recombination_rate": 1e-8}, "params": {}}
    assert block_size(cfg) == 21_000_000
    assert block_size({**cfg, "params": {"gone2": {"block_size": 30_000_000}}}) == 30_000_000


HEADER = ("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=300>\n##contig=<ID=chr2,length=300>\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")


def snp(chrom, pos):
    return f"{chrom}\t{pos}\t.\tA\tG\t.\t.\t.\tGT\t0/1\n"


def test_replicate_renumbers_drawn_blocks_as_distinct_chromosomes(tmp_path):
    vcf = tmp_path / "input.vcf"
    vcf.write_text(HEADER + snp("chr1", 5) + snp("chr1", 50) + snp("chr1", 150) + snp("chr1", 160)
                   + snp("chr2", 30))
    blocks = tile_blocks([("chr1", 1, 300), ("chr2", 1, 300)], 100)
    # 5e-3 per base: 45 bp span 22.5 cM (kept), 10 bp 5 cM and a lone SNP 0 cM (left out)
    cfg = {"species": {"recombination_rate": 5e-3}, "params": {"gone2": {"block_size": 100}}}
    index = tmp_path / "blocks.tsv"
    index_blocks(cfg, vcf, blocks, index)
    rows = read_tsv(index)
    assert [(r["block"], r["snps"], r["kept"]) for r in rows] == [
        ("1", "2", "True"), ("2", "2", "False"), ("3", "0", "False"), ("4", "1", "False"),
        ("5", "0", "False"), ("6", "0", "False")]
    rows[1]["kept"] = "True"  # keep block 2 as well, to draw two blocks
    out = tmp_path / "replicate.vcf"
    write_replicate(vcf, [r for r in rows if r["kept"] == "True"], [1, 1, 0], out)
    body = [line.split("\t")[:2] for line in out.read_text().splitlines() if not line.startswith("#")]
    assert body == [["1", "50"], ["1", "60"], ["2", "50"], ["2", "60"], ["3", "5"], ["3", "50"]]
    header = [line for line in out.read_text().splitlines() if line.startswith("#")]
    assert header == ["##fileformat=VCFv4.2", HEADER.splitlines()[-1]]  # no contig of the source


def test_draw_is_with_replacement_and_seeded():
    a = draw(50, seed=11)
    assert len(a) == 50 and all(0 <= i < 50 for i in a)
    assert len(set(a)) < 50  # with replacement: 50 draws among 50 repeat some
    assert draw(50, seed=11) == a and draw(50, seed=12) != a


def test_percentile_interval():
    assert percentile_interval([float(v) for v in range(101)]) == pytest.approx((2.5, 97.5))


# ---- through the workflow -------------------------------------------------------------------------
# 100 kb chromosomes at 2.5e-5 per base span 250 cM: 10 blocks of 10 kb (25 cM) each, 30 in
# all (the synthetic SNPs are too sparse for the default 21 cM: their span falls under 20 cM)
SPECIES = {"recombination_rate": 2.5e-5, "generation_time": 2.5}
REPLICATES, POINT_RUNS, BLOCKS = 4, 3, 30


def bootstrap_cfg(tmp_path, dataset, params=None, species=None):
    return make_cfg(tmp_path, dataset, {"bootstrap_replicates": REPLICATES, "point_runs": POINT_RUNS, "block_size": 10_000,
                                        "threads": 1,
                                        **(params or {})}, species={**SPECIES, **(species or {})})


@pytest.fixture(scope="module")
def boot(run_snakemake, synthetic, tmp_path_factory):
    cfg, config_path = bootstrap_cfg(tmp_path_factory.mktemp("gone2_boot"), synthetic)
    res = run_snakemake(config_path)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg


def test_bootstrap_is_the_default_with_seeded_replicates_and_point_runs(boot):
    runs = gone2_dir(boot) / "runs"
    for g in GROUPS:
        for i in range(1, REPLICATES + 1):
            status = json.loads((replicate_dir(runs, g, i) / "status.json").read_text())
            assert status["status"] == "ok"
            assert status["seed"] == derive_seed(boot["seed"], "gone2-bootstrap", g, i)
            assert status["block_seed"] == derive_seed(boot["seed"], "gone2-blocks", g, i)
            kept = [int(b["block"]) for b in read_tsv(gone2_dir(boot) / f"{g}.blocks.tsv") if b["kept"] == "True"]
            assert len(status["blocks"]) == len(kept) and set(status["blocks"]) <= set(kept)
        assert [json.loads((run_dir(runs, g, i) / "status.json").read_text())["status"]
                for i in range(1, POINT_RUNS + 1)] == ["ok"] * POINT_RUNS
        assert not run_dir(runs, g, POINT_RUNS + 1).exists()  # not the 30 runs of the runs mode


def test_summary_is_the_point_run_median_with_bootstrap_percentiles(boot):
    for g in GROUPS:
        point = read_tsv(gone2_dir(boot) / f"{g}.runs.tsv")
        reps = read_tsv(gone2_dir(boot) / f"{g}.bootstrap.tsv")
        summary = read_tsv(gone2_dir(boot) / f"{g}.summary.tsv")
        assert list(summary[0]) == ["generation", "years", "n_runs", "ne", "ne_low", "ne_high", "interval"]
        assert {s["interval"] for s in summary} == {"bootstrap percentiles"}
        assert list(reps[0]) == ["generation", *(f"b{i}" for i in range(1, REPLICATES + 1))]
        for p, b, s in zip(point, reps, summary):
            assert s["generation"] == p["generation"] == b["generation"]
            assert int(s["n_runs"]) == POINT_RUNS
            assert float(s["ne"]) == pytest.approx(statistics.median(float(v) for k, v in p.items() if k != "generation"))
            boot_values = sorted(float(v) for k, v in b.items() if k != "generation")
            # four replicates: percentile 2.5 lies 0.075 of the way from the smallest to the next
            assert float(s["ne_low"]) == pytest.approx(boot_values[0] + 0.075 * (boot_values[1] - boot_values[0]))
            assert float(s["ne_high"]) == pytest.approx(boot_values[3] - 0.075 * (boot_values[3] - boot_values[2]))


def test_robustness_is_the_median_over_point_runs(boot):
    rows = read_tsv(gone2_dir(boot) / "gone2_robustness.tsv")
    assert list(rows[0])[7:10] == ["g", "g_low", "g_high"]
    runs = gone2_dir(boot) / "runs"
    for g in GROUPS:
        per_run = [{r["generation"]: r["g"] for r in run_g(boot, run_dir(runs, g, i))} for i in range(1, POINT_RUNS + 1)]
        for r in (r for r in rows if r["group"] == g):
            values = [run[int(r["generation"])] for run in per_run]
            assert int(r["n_runs"]) == POINT_RUNS
            assert float(r["g"]) == pytest.approx(statistics.median(values))
            assert min(values) <= float(r["g_low"]) <= float(r["g_high"]) <= max(values)


def test_block_table_per_group(boot):
    for g in GROUPS:
        blocks = read_tsv(gone2_dir(boot) / f"{g}.blocks.tsv")
        assert len(blocks) == BLOCKS
        assert all(int(b["end"]) - int(b["start"]) + 1 == 10_000 for b in blocks)
        assert all((b["kept"] == "True") == (float(b["span_cm"]) >= 20) for b in blocks)


def test_figures(boot):
    figs = gone2_dir(boot) / "figures"
    for g in GROUPS:
        assert (figs / f"gone2_{g}.png").stat().st_size > 0
        assert (figs / f"gone2_robustness_{g}.png").stat().st_size > 0


def test_same_seed_and_any_group_order_give_identical_results(boot, run_snakemake, synthetic, tmp_path):
    cfg, config_path = bootstrap_cfg(tmp_path, synthetic)
    header, *rows = synthetic["metadata"].read_text().splitlines(True)
    reordered = tmp_path / "samples.meta.txt"  # popC first, samples kept in their order within a group
    reordered.write_text(header + "".join(sorted(rows, key=lambda r: r.split("\t")[1], reverse=True)))
    cfg["input"]["metadata"]["table"] = str(reordered)
    config_path.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(config_path)
    assert res.returncode == 0, res.stdout + res.stderr
    for g in GROUPS:
        for name in (f"{g}.bootstrap.tsv", f"{g}.summary.tsv"):
            assert (gone2_dir(cfg) / name).read_bytes() == (gone2_dir(boot) / name).read_bytes(), name


def test_fewer_than_20_blocks_falls_back_to_independent_runs(run_snakemake, synthetic, tmp_path):
    # 1e-5 per base: 100 cM per chromosome, 4 blocks of the default 21 cM each, 12 in all
    cfg, config_path = bootstrap_cfg(tmp_path, synthetic, {"runs": 2, "block_size": None},
                                     species={"recombination_rate": 1e-5})
    res = run_snakemake(config_path)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "12 blocks" in res.stdout + res.stderr and "independent runs" in res.stdout + res.stderr
    runs = gone2_dir(cfg) / "runs" / "popA"
    assert sorted(p.name for p in runs.iterdir()) == ["r1", "r2"]
    assert not (gone2_dir(cfg) / "popA.bootstrap.tsv").exists()


def test_group_with_too_few_blocks_holding_snps_gets_its_point_runs_summary(run_snakemake, synthetic, tmp_path):
    """33 blocks of the default 21 cM are tiled, but the sparse synthetic SNPs span less
    than 20 cM in many of them: groups left with fewer than 20 skip the bootstrap."""
    cfg, config_path = bootstrap_cfg(tmp_path, synthetic, {"block_size": None})
    res = run_snakemake(config_path)
    assert res.returncode == 0, res.stdout + res.stderr
    short = [g for g in GROUPS
             if sum(b["kept"] == "True" for b in read_tsv(gone2_dir(cfg) / f"{g}.blocks.tsv")) < 20]
    assert short  # the case under test happens on this dataset
    for g in short:
        status = json.loads((replicate_dir(gone2_dir(cfg) / "runs", g, 1) / "status.json").read_text())
        assert status["status"] == "skipped"
        assert not (replicate_dir(gone2_dir(cfg) / "runs", g, 1) / "run_GONE2_Ne").exists()
        summary = read_tsv(gone2_dir(cfg) / f"{g}.summary.tsv")
        assert {s["interval"] for s in summary} == {"t-interval"}
        assert all(int(s["n_runs"]) == POINT_RUNS for s in summary)
        assert g in res.stdout + res.stderr and "no block bootstrap" in res.stdout + res.stderr


def test_blocks_under_20_cm_are_refused(run_snakemake, synthetic, tmp_path):
    _cfg, config_path = bootstrap_cfg(tmp_path, synthetic, {"block_size": 5000})  # 12.5 cM at 2.5e-5
    res = run_snakemake(config_path, "--dry-run")
    assert res.returncode != 0
    assert "params.gone2.block_size" in res.stdout + res.stderr


def test_uncertainty_must_be_bootstrap_or_runs(run_snakemake, synthetic, tmp_path):
    _cfg, config_path = bootstrap_cfg(tmp_path, synthetic, {"uncertainty": "jackknife"})
    res = run_snakemake(config_path, "--dry-run")
    assert res.returncode != 0
    assert "params.gone2.uncertainty" in res.stdout + res.stderr
