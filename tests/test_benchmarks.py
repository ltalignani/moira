"""Benchmark summary: Snakemake's per-job benchmark files aggregated per rule, on
fabricated benchmark files."""
from moira.benchmarks import COLUMNS, summary, write_summary
from moira.tables import read_tsv

HEADER = "s\th:m:s\tmax_rss\tmax_vms\tmax_uss\tmax_pss\tio_in\tio_out\tmean_load\tcpu_time\n"


def bench(path, s, rss="NA", load="NA", cpu="NA"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(HEADER + f"{s}\t0:00:00\t{rss}\tNA\tNA\tNA\tNA\tNA\t{load}\t{cpu}\n")


RULES = {
    "prep_mask": {"benchmark": "prep_mask.{chrom}.tsv", "threads": 1, "mem_mb": 2000},
    "prep_mask_median": {"benchmark": "prep_mask_median.tsv", "threads": 1, "mem_mb": 1000},
    "demography_gone2_run": {"benchmark": "demography_gone2_run/{group}/{run}.tsv", "threads": 4, "mem_mb": 8000},
}


def test_each_job_is_counted_under_the_rule_its_benchmark_path_names(tmp_path):
    bench(tmp_path / "prep_mask.chr1.tsv", 2.0, rss="100.5", load="90", cpu="1.8")
    bench(tmp_path / "prep_mask.chr2.tsv", 4.0, rss="300.0", load="95", cpu="3.9")
    bench(tmp_path / "prep_mask.chr3.tsv", 9.0)  # too short to be sampled: no memory measure
    bench(tmp_path / "prep_mask_median.tsv", 0.5)  # not prep_mask with chrom "median"
    for run in range(3):
        bench(tmp_path / "demography_gone2_run" / "pop.A" / f"{run}.tsv", 10.0 * (run + 1), rss="2000")
    rows = {r["rule"]: r for r in summary(tmp_path, RULES)}
    assert list(rows) == ["demography_gone2_run", "prep_mask", "prep_mask_median"]  # longest total time first
    assert rows["prep_mask"] == {
        "rule": "prep_mask", "jobs": 3, "threads": 1, "mem_mb": 2000, "s_total": 15.0, "s_median": 4.0,
        "s_max": 9.0, "max_rss_mb": 300.0, "rss_measured": 2, "cpu_time_total": 5.7, "mean_load_median": 92.5}
    assert rows["demography_gone2_run"]["jobs"] == 3 and rows["demography_gone2_run"]["s_total"] == 60.0
    assert rows["prep_mask_median"]["max_rss_mb"] is None and rows["prep_mask_median"]["rss_measured"] == 0


def test_a_benchmark_no_rule_declares_is_reported_apart(tmp_path):
    bench(tmp_path / "old_rule.tsv", 1.0)
    rows = summary(tmp_path, RULES)
    assert [(r["rule"], r["jobs"], r["threads"]) for r in rows] == [("(no rule of this workflow)", 1, None)]


def test_the_summary_file_is_rewritten_only_when_it_changes(tmp_path):
    bench(tmp_path / "b" / "prep_mask_median.tsv", 0.5)
    out = tmp_path / "benchmark_summary.tsv"
    assert write_summary(out, summary(tmp_path / "b", RULES)) is True
    assert list(read_tsv(out)[0]) == COLUMNS
    assert write_summary(out, summary(tmp_path / "b", RULES)) is False  # same content: file left alone
    bench(tmp_path / "b" / "prep_mask_median.tsv", 0.7)
    assert write_summary(out, summary(tmp_path / "b", RULES)) is True
    assert read_tsv(out)[0]["s_total"] == "0.7"


def test_a_rule_left_out_is_neither_reported_nor_counted_as_unknown(tmp_path):
    bench(tmp_path / "prep_mask_median.tsv", 0.5)
    assert summary(tmp_path, RULES, leave_out=("prep_mask_median",)) == []


def test_an_unreadable_benchmark_file_is_skipped(tmp_path):
    bench(tmp_path / "prep_mask_median.tsv", 0.5)
    (tmp_path / "prep_mask.chr1.tsv").write_bytes(b"s\th:m:s\n\xff\xfe\x00 not text\n")
    assert [(r["rule"], r["jobs"]) for r in summary(tmp_path, RULES)] == [("prep_mask_median", 1)]
