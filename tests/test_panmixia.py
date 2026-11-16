"""Panmixia test building blocks: joint spectrum with projection, folding, the
panmictic expectation, the statistic and the permutation p-value."""
import numpy as np
import pytest

from moira import panmixia, sfs


# ---- joint spectrum ------------------------------------------------------------------------
def test_joint_spectrum_projects_each_group_hypergeometrically():
    # one site: group A has 2 of 4 called chromosomes, projected to 2 -> (1/6, 4/6, 1/6);
    # group B has 1 of 2, kept at 2 -> (0, 1, 0)
    joint = panmixia.joint_spectrum(an_a=[4], ac_a=[2], an_b=[2], ac_b=[1], n_a=2, n_b=2)
    assert joint == pytest.approx(np.array([[0, 1 / 6, 0], [0, 4 / 6, 0], [0, 1 / 6, 0]]))


def test_sites_with_too_few_called_chromosomes_in_either_group_are_dropped():
    joint = panmixia.joint_spectrum(an_a=[4, 1], ac_a=[2, 0], an_b=[1, 2], ac_b=[1, 1], n_a=2, n_b=2)
    assert joint.sum() == 0


# ---- folding -------------------------------------------------------------------------------
def test_folding_maps_each_cell_onto_its_minor_allele_counterpart():
    # n_a = 2, n_b = 1: cells with i + j above 3/2 fold onto (2 - i, 1 - j)
    folded = panmixia.fold(np.arange(6.0).reshape(3, 2))
    assert folded.tolist() == [[5, 5], [5, 0], [0, 0]]


def test_folding_keeps_one_of_two_cells_on_the_middle_line():
    # n_a = n_b = 1: (0,1) and (1,0) both hold one copy of two: they merge into (0,1)
    folded = panmixia.fold(np.array([[1.0, 2.0], [3.0, 4.0]]))
    assert folded.tolist() == [[5, 5], [0, 0]]


# ---- panmictic expectation -----------------------------------------------------------------
def test_expectation_splits_the_pooled_copies_at_random():
    # one site, 2 copies among 4 chromosomes, 1 drawn for each group without replacement
    expected = panmixia.expectation(an_a=[2], ac_a=[1], an_b=[2], ac_b=[1], n_a=1, n_b=1)
    assert expected == pytest.approx(np.array([[1 / 6, 1 / 3], [1 / 3, 1 / 6]]))


def test_expectation_has_the_observed_number_of_sites():
    rng = np.random.default_rng(3)
    an_a, an_b = rng.integers(8, 11, 200), rng.integers(6, 9, 200)
    ac_a, ac_b = rng.integers(0, 7, 200), rng.integers(0, 6, 200)
    args = {"an_a": an_a, "ac_a": ac_a, "an_b": an_b, "ac_b": ac_b, "n_a": 8, "n_b": 6}
    assert panmixia.expectation(**args).sum() == pytest.approx(panmixia.joint_spectrum(**args).sum())


def test_expectation_margins_are_the_pooled_spectrum_projected_to_each_group():
    # a random draw of n_a of the pooled chromosomes: A's margin is the pooled sample projected to n_a
    rng = np.random.default_rng(5)
    an_a, an_b = rng.integers(8, 11, 300), rng.integers(6, 9, 300)
    ac_a, ac_b = rng.integers(0, 7, 300), rng.integers(0, 6, 300)
    expected = panmixia.expectation(an_a=an_a, ac_a=ac_a, an_b=an_b, ac_b=ac_b, n_a=8, n_b=6)
    assert expected.sum(axis=1) == pytest.approx(sfs.project(an_a + an_b, ac_a + ac_b, 8))
    assert expected.sum(axis=0) == pytest.approx(sfs.project(an_a + an_b, ac_a + ac_b, 6))


# ---- statistic and p-value -----------------------------------------------------------------
def test_statistic_ignores_the_monomorphic_corners():
    observed = np.array([[9.0, 4.0], [2.0, 9.0]])
    expected = np.array([[1.0, 2.0], [4.0, 1.0]])
    # (4-2)^2/3 + (2-4)^2/3
    assert panmixia.statistic(observed, expected) == pytest.approx(8 / 3)


def test_statistic_skips_cells_empty_in_both_spectra():
    assert panmixia.statistic(np.array([[0.0, 0.0, 1.0], [0.0, 1.0, 0.0]]),
                              np.array([[0.0, 0.0, 1.0], [0.0, 1.0, 0.0]])) == 0


def test_p_value_counts_the_observed_labelling_among_the_permutations():
    assert panmixia.p_value(5.0, [1.0, 5.0, 7.0, 2.0]) == pytest.approx(3 / 5)


# ---- configuration -------------------------------------------------------------------------
def test_validation_refuses_a_projection_that_is_not_a_map_of_integers():
    from moira.config import ConfigError
    with pytest.raises(ConfigError, match="projection"):
        panmixia.validate({"params": {"panmixia": {"projection": {"popA": 1.5}}},
                           "genome": {"chromosomes": {}}})
