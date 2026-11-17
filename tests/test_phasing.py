"""Phasing helpers through their public functions: the linear genetic map made
from a constant recombination rate, the restoration of calls missing before
phasing and the checks of the phased output, and the seeds of the runs."""
import pytest

from moira import phasing


def test_constant_rate_gives_a_two_point_linear_map_in_shapeit5_format():
    # 1e-8 per base per generation is 1 cM per Mb
    text = phasing.linear_map("chr2", 2_000_000, 1e-8)
    lines = text.splitlines()
    assert lines[0].split() == ["pos", "chr", "cM"]
    rows = [line.split() for line in lines[1:]]
    assert [(int(p), c) for p, c, _cm in rows] == [(1, "chr2"), (2_000_000, "chr2")]
    assert float(rows[0][2]) == pytest.approx(1e-6)
    assert float(rows[1][2]) == pytest.approx(2.0)


def _rec(pos, *gts):
    return ["chr1", str(pos), ".", "A", "G", ".", "PASS", ".", "GT", *gts]


def test_calls_missing_before_phasing_are_missing_after_it_and_counted():
    before = [_rec(10, "0/1", "./.", "1/1"), _rec(20, ".", "0/0", "0/1")]
    after = [_rec(10, "1|0", "0|0", "1|1"), _rec(20, "0|1", "0|0", "1|0")]
    counts = {}
    out = list(phasing.restore_missing(iter(before), iter(after), counts))
    assert [r[9:] for r in out] == [["1|0", ".|.", "1|1"], [".|.", "0|0", "1|0"]]
    assert counts == {"sites": 2, "missing_restored": 2}


def test_a_site_lost_by_phasing_fails():
    before = [_rec(10, "0/1"), _rec(20, "0/1")]
    with pytest.raises(phasing.OutputMismatch, match="2 sites before phasing, 1 after"):
        list(phasing.restore_missing(iter(before), iter([_rec(10, "0|1")]), {}))


def test_a_site_moved_by_phasing_fails():
    with pytest.raises(phasing.OutputMismatch, match="position 20"):
        list(phasing.restore_missing(iter([_rec(20, "0/1")]), iter([_rec(21, "0|1")]), {}))


def _cfg(seed, chroms):
    return {"seed": seed, "genome": {"chromosomes": {c: {"type": "autosome"} for c in chroms}}}


def test_seed_of_a_chromosome_depends_on_its_name_not_on_the_other_chromosomes():
    one = phasing.run_seed(_cfg(42, ["chr1", "chr2", "chr3"]), "chr2")
    assert one == phasing.run_seed(_cfg(42, ["chr2"]), "chr2")
    assert one != phasing.run_seed(_cfg(42, ["chr1", "chr2"]), "chr1")
    assert one != phasing.run_seed(_cfg(43, ["chr2"]), "chr2")
    assert 1 <= one < 2**31 and one != 15052011  # never SHAPEIT5's fixed default seed


def test_an_output_with_other_samples_or_another_order_fails():
    phasing.check_samples(["S01", "S02"], ["S01", "S02"])
    with pytest.raises(phasing.OutputMismatch, match="samples"):
        phasing.check_samples(["S01", "S02"], ["S02", "S01"])
