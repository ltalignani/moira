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


# ---- genetic map file (species.recombination_rate: {map: path}) ----------------
def _map(tmp_path, text):
    p = tmp_path / "map.tsv"
    p.write_text(text)
    return p


GOOD_MAP = "chrom\tpos\tcM\nchr1\t1\t0\nchr1\t50000\t0.4\nchr1\t100000\t1.5\nchr2\t10\t0\nchr2\t90000\t2\n"


def test_a_map_file_is_split_per_chromosome_into_shapeit5_format(tmp_path):
    path = _map(tmp_path, GOOD_MAP)
    one = [line.split() for line in phasing.chromosome_map(path, "chr1").splitlines()]
    assert one == [["pos", "chr", "cM"], ["1", "chr1", "0"], ["50000", "chr1", "0.4"], ["100000", "chr1", "1.5"]]
    two = [line.split() for line in phasing.chromosome_map(path, "chr2").splitlines()]
    assert two == [["pos", "chr", "cM"], ["10", "chr2", "0"], ["90000", "chr2", "2"]]


def test_a_well_formed_map_holding_every_phased_chromosome_passes(tmp_path):
    assert phasing.map_problems(_map(tmp_path, GOOD_MAP), ["chr1", "chr2"]) == []


def test_a_map_with_decreasing_positions_is_refused(tmp_path):
    path = _map(tmp_path, GOOD_MAP.replace("chr1\t100000\t1.5", "chr1\t40000\t1.5"))
    (problem,) = phasing.map_problems(path, ["chr1", "chr2"])
    assert "chr1" in problem and "position" in problem and "40000" in problem


def test_a_map_with_decreasing_cm_is_refused(tmp_path):
    path = _map(tmp_path, GOOD_MAP.replace("chr2\t90000\t2", "chr2\t90000\t-1"))
    (problem,) = phasing.map_problems(path, ["chr1", "chr2"])
    assert "chr2" in problem and "cM" in problem


def test_a_map_missing_a_phased_chromosome_is_refused(tmp_path):
    (problem,) = phasing.map_problems(_map(tmp_path, GOOD_MAP), ["chr1", "chr2", "chr3"])
    assert "chr3" in problem and "chr1" not in problem


def test_every_problem_of_a_map_is_listed(tmp_path):
    bad = GOOD_MAP.replace("chr1\t100000\t1.5", "chr1\t40000\t1.5").replace("chr2\t90000\t2", "chr2\t90000\t-1")
    assert len(phasing.map_problems(_map(tmp_path, bad), ["chr1", "chr2", "chr3"])) == 3


def test_a_map_without_its_header_or_with_a_bad_value_is_refused(tmp_path):
    assert "header" in phasing.map_problems(_map(tmp_path, "pos\tchr\tcM\n1\tchr1\t0\n"), ["chr1"])[0]
    bad = phasing.map_problems(_map(tmp_path, "chrom\tpos\tcM\nchr1\tone\t0\n"), ["chr1"])
    assert bad and "line 2" in bad[0]
    assert "not found" in phasing.map_problems(tmp_path / "absent.tsv", ["chr1"])[0]
    assert "finite" in phasing.map_problems(_map(tmp_path, "chrom\tpos\tcM\nchr1\t1\tnan\n"), ["chr1"])[0]


# ---- seed check: disagreement between two runs --------------------------------
def test_switch_rate_counts_phase_flips_between_consecutive_heterozygous_calls():
    # sample 1: hets at every site, run 2 flips the phase at sites 2-3 (two switches of three)
    # sample 2: same phase throughout, one homozygous and one missing call in between (no switch of two)
    run1 = [["0|1", "1|0"], ["0|1", "1|1"], ["1|0", ".|."], ["0|1", "0|1"], ["0|0", "1|0"]]
    run2 = [["0|1", "1|0"], ["1|0", "1|1"], ["0|1", "0|1"], ["0|1", "0|1"], ["0|0", "1|0"]]
    assert phasing.switch_rate(iter(run1), iter(run2)) == pytest.approx(2 / 5)


def test_identical_runs_disagree_nowhere_and_a_whole_flip_is_no_switch():
    run1 = [["0|1"], ["1|0"], ["0|1"]]
    assert phasing.switch_rate(iter(run1), iter(run1)) == 0
    assert phasing.switch_rate(iter(run1), iter([["1|0"], ["0|1"], ["1|0"]])) == 0


def test_switch_rate_is_undefined_without_two_heterozygous_calls_in_a_sample():
    assert phasing.switch_rate(iter([["0|1"], ["0|0"]]), iter([["1|0"], ["0|0"]])) is None


def test_the_seed_check_run_has_its_own_seed():
    cfg = _cfg(42, ["chr1"])
    assert phasing.check_seed(cfg, "chr1") not in (phasing.run_seed(cfg, "chr1"), 15052011)
    assert phasing.check_seed(cfg, "chr1") == phasing.check_seed(_cfg(42, ["chr1", "chr2"]), "chr1")
