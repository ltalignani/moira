"""BayPass building blocks: contrast matrix, Omega SNP set (thinning, declared
inversions left out), slices of SNPs, the allele count file."""
import numpy as np
import pytest

from moira import baypass


def test_contrast_matrix_has_one_row_per_contrast_with_plus_one_for_the_first_group():
    contrasts, rows = baypass.contrast_matrix(["popA", "popB", "popC"])
    assert contrasts == ["popA_vs_popB", "popA_vs_popC", "popB_vs_popC"]
    assert rows == [[1, -1, 0], [1, 0, -1], [0, 1, -1]]


def test_thinning_keeps_the_first_snp_then_the_next_one_far_enough():
    pos = np.array([100, 500, 1100, 1150, 2100, 2101, 5000])
    assert baypass.spaced_sites(pos, 1000).tolist() == [True, False, True, False, True, False, True]


def test_omega_set_leaves_out_the_declared_inversions():
    inversions = [{"name": "2La", "chrom": "chr2", "start": 200, "end": 400}]
    pos = np.array([100, 200, 300, 400, 401])
    assert baypass.outside_inversions(pos, "chr2", inversions).tolist() == [True, False, False, False, True]
    assert baypass.outside_inversions(pos, "chr1", inversions).all()


def test_slices_cover_every_snp_the_last_one_shorter():
    assert baypass.slice_bounds(120_000, 50_000) == [(0, 50_000), (50_000, 100_000), (100_000, 120_000)]
    assert baypass.slice_bounds(10, 50_000) == [(0, 10)]


def test_count_file_lists_reference_then_alternate_counts_per_group():
    ac = np.array([[[8, 2], [5, 5]], [[10, 0], [9, 1]]])  # sites x groups x (ref, alt)
    assert baypass.count_lines(ac) == ["8 2 5 5", "10 0 9 1"]


def test_sites_need_the_minimum_frequency_and_calls_in_every_group():
    ac = np.array([[[10, 0], [10, 0]],      # monomorphic: dropped
                   [[9, 1], [10, 0]],       # pooled MAF 0.05: kept at 0.01
                   [[10, 0], [0, 0]],       # no call in the second group: dropped
                   [[5, 5], [4, 6]]])
    assert baypass.keep_sites(ac, 0.01).tolist() == [False, True, False, True]
    assert baypass.keep_sites(ac, 0.1).tolist() == [False, False, False, True]


def test_validation_refuses_an_unknown_omega_region_set():
    from moira.config import ConfigError
    with pytest.raises(ConfigError, match="omega_region_set"):
        baypass.validate({"params": {"baypass": {"omega_region_set": "free"}}, "genome": {"chromosomes": {}}})
