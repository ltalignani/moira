"""Stairway Plot 2: the site frequency spectrum Moira computes (hypergeometric
projection, folding, polarisation by the ancestral allele, choice of the projected
sample size), the breakpoint defaults and the gather step's success threshold.
Expected values are worked out by hand."""
import json

import pytest

from moira import stairway


# ---- projection -------------------------------------------------------------------------
def test_projection_spreads_each_site_over_the_hypergeometric_bins():
    # AN=4, 2 derived, drawn 2: P(0)=1/6, P(1)=4/6, P(2)=1/6
    assert stairway.project([4], [2], 2) == pytest.approx([1 / 6, 4 / 6, 1 / 6])


def test_projection_sums_sites_and_keeps_sites_already_at_n():
    # AN=4 x=1 -> n=3: P(0)=1/4, P(1)=3/4 ; AN=4 x=3 -> P(2)=3/4, P(3)=1/4 ; AN=3 x=2 -> bin 2
    assert stairway.project([4, 4, 3], [1, 3, 2], 3) == pytest.approx([1 / 4, 3 / 4, 3 / 4 + 1, 1 / 4])


def test_projection_drops_sites_with_fewer_chromosomes_than_n():
    # AN=2 dropped; AN=4 x=2 -> n=3: P(1)=P(2)=2/4
    assert stairway.project([2, 4], [1, 2], 3) == pytest.approx([0.0, 0.5, 0.5, 0.0])


def test_folding_adds_complementary_bins_and_keeps_the_middle_one():
    # n=4, unfolded bins 1..3 = 5, 7, 2 -> folded 1..2 = 5+2, 7
    assert stairway.fold([5, 7, 2], 4) == [7, 7]
    # n=5, bins 1..4 -> folded 1..2 = b1+b4, b2+b3
    assert stairway.fold([1, 2, 3, 4], 5) == [5, 5]


# ---- polarisation -------------------------------------------------------------------------
def test_derived_allele_is_the_one_differing_from_the_ancestral_allele():
    an, x, dropped = stairway.polarize(ref=["A", "C", "G", "T", "A"], alt=["G", "T", "A", "C", "C"],
                                       an=[10, 10, 10, 10, 10], ac=[3, 4, 2, 1, 6],
                                       ancestral=["A", "t", ".", "G", ""])
    # site 1: ancestral = REF, derived = ALT (3); site 2: ancestral = ALT, derived = REF (10-4);
    # site 3 missing, site 4 neither allele, site 5 empty: dropped
    assert list(an) == [10, 10]
    assert list(x) == [3, 6]
    assert dropped == 3


# ---- projected sample size ----------------------------------------------------------------
def test_default_projection_is_the_largest_n_keeping_ninety_percent_of_sites():
    assert stairway.choose_projection([20] * 9 + [10]) == 20
    assert stairway.choose_projection([20] * 8 + [18, 10]) == 18
    assert stairway.choose_projection([20] * 7 + [18, 16, 10]) == 16


def test_default_breakpoints_are_the_quartiles_of_nseq_minus_one():
    assert stairway.default_nrand(56) == [13, 27, 41, 55]
    assert stairway.default_nrand(20) == [4, 9, 14, 19]


# ---- gather threshold ---------------------------------------------------------------------
def test_gather_stops_below_the_minimum_success_fraction(tmp_path):
    cfg = {"params": {"stairway_plot": {"ninput": 5, "nrand": [3, 6]}}, "seed": 1,
           "species": {"mutation_rate": 1e-8, "generation_time": 1.0}}
    rundir = tmp_path / "runs"
    for q in (1, 2):
        for i in range(1, 6):
            d = stairway.run_dir(rundir, "popA", q, i)
            d.mkdir(parents=True)
            ok = not (q == 2 and i <= 2)  # 2 of 10 failed: 80% < 90%
            (d / "status.json").write_text(json.dumps({"status": "ok" if ok else "failed"}))
    with pytest.raises(SystemExit, match="8 of 10"):
        stairway.gather(cfg, "popA", tmp_path / "spectrum.tsv", rundir, tmp_path / "install",
                        tmp_path / "work", tmp_path / "summary.tsv", tmp_path / "training.tsv")


def test_validation_refuses_a_projection_under_five():
    from moira.config import ConfigError
    with pytest.raises(ConfigError, match="projection"):
        stairway.validate({"params": {"stairway_plot": {"projection": 4}}, "genome": {"chromosomes": {}}})


def test_mutation_rate_outside_the_plausible_range_draws_a_warning():
    from moira.config import mutation_rate_warning
    cfg = {"analyses": ["stairway_plot"], "species": {"mutation_rate": 1e-5}}
    assert "per site per generation" in mutation_rate_warning(cfg)
    assert mutation_rate_warning({**cfg, "species": {"mutation_rate": 1e-8}}) is None
    assert mutation_rate_warning({"analyses": ["pca"], "species": {"mutation_rate": 1e-5}}) is None


# ---- site parsing and breakpoints ---------------------------------------------------------
def test_a_site_without_allele_counts_is_refused_with_a_clear_message(tmp_path):
    text = "100\tA\tG\t20\t3\n200\tC\tT\t.\t.\n"
    with pytest.raises(SystemExit, match="site 200 has no AN/AC"):
        stairway.parse_sites(text, tmp_path / "chr1.bcf")


def test_breakpoints_used_are_capped_at_n_minus_two():
    # n = 20: the default quartiles of n-1 are 4, 9, 14, 19; Stairway uses at most 18
    assert [stairway.breakpoints(k, 20) for k in stairway.default_nrand(20)] == [4, 9, 14, 18]
