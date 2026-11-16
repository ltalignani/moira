"""XP-EHH and windowed Fst/Dxy building blocks: site filters, windows, Dxy per
callable base, genome-wide standardisation."""
import numpy as np
import pytest

from moira import windowed_fst_dxy as wfd
from moira import xpehh


# ---- XP-EHH --------------------------------------------------------------------------------
def test_xpehh_sites_are_complete_with_a_pooled_minor_count_above_the_floor():
    # 20 haplotypes in each group, 40 in all: floor(0.05 * 40) = 2, so the minor count must exceed 2
    a, b = np.zeros((4, 20), dtype="i1"), np.zeros((4, 20), dtype="i1")
    a[0, :2] = 1                                  # pooled minor count 2: dropped
    a[1, :2] = 1
    b[1, :1] = 1                                  # 3: kept
    a[2, :] = 1
    b[2, :17] = 1                                 # minor allele is REF, 3 copies: kept
    a[3, :10] = 1
    b[3, 0] = -1                                  # missing haplotype: dropped
    assert xpehh.keep_sites(a, b, 0.05).tolist() == [False, True, True, False]


def test_standardisation_uses_every_chromosome_of_the_contrast():
    raw = {"chr1": np.array([1.0, 3.0, np.nan]), "chr2": np.array([5.0, 7.0])}
    std = xpehh.standardize_genome(raw)
    values = np.array([1.0, 3.0, 5.0, 7.0])
    expected = (values - values.mean()) / values.std()
    assert np.concatenate([std["chr1"][:2], std["chr2"]]) == pytest.approx(expected)
    assert np.isnan(std["chr1"][2])


# ---- windowed Fst and Dxy ------------------------------------------------------------------
def test_windows_of_snps_slide_by_the_step_and_only_complete_windows_are_kept():
    assert wfd.window_bounds(2400, 1000, 500) == [(0, 1000), (500, 1500), (1000, 2000)]
    assert wfd.window_bounds(900, 1000, 500) == []


def test_pair_sites_are_biallelic_segregating_and_above_the_minor_frequency():
    ac_a = np.array([[10, 0], [9, 1], [10, 0], [5, 5]])
    ac_b = np.array([[10, 0], [10, 0], [9, 1], [5, 5]])
    # pooled minor frequencies 0, 0.05, 0.05, 0.5; threshold 0.05 is strict
    assert wfd.keep_sites(ac_a, ac_b, 0.05).tolist() == [False, False, False, True]
    assert wfd.keep_sites(ac_a, ac_b, 0.01).tolist() == [False, True, True, True]


def test_dxy_is_the_summed_divergence_per_callable_base_of_the_window_span():
    pos = np.array([10, 20, 30, 40])
    per_site = np.array([0.5, 0.5, 1.0, 1.0])
    callable_ = np.ones(50, dtype=bool)
    callable_[14:19] = False                      # bases 15..19 not callable
    # window 1: bases 10..20, 11 bases, 5 masked -> 6; window 2: bases 30..40, 11 bases
    dxy, bases = wfd.windowed_dxy(pos, per_site, [(0, 2), (2, 4)], callable_)
    assert bases.tolist() == [6, 11]
    assert dxy == pytest.approx([1.0 / 6, 2.0 / 11])
