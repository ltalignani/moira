"""H12 building blocks: fixed SNP windows and the site filter."""
import numpy as np
import pytest

from moira import h12


def test_windows_hold_a_fixed_number_of_snps_and_the_incomplete_last_one_is_dropped():
    assert h12.window_bounds(2500, 1000) == [(0, 1000), (1000, 2000)]
    assert h12.window_bounds(999, 1000) == []


def test_sites_kept_are_complete_and_reach_the_minimum_minor_allele_frequency():
    n = 200  # haplotypes
    sites = np.zeros((5, n), dtype="i1")
    sites[0, :2] = 1                    # 2 of 200: MAF 0.01, kept (bound included)
    sites[1, :1] = 1                    # 1 of 200: MAF 0.005, dropped
    sites[2, :150] = 1                  # minor allele is REF: MAF 0.25, kept
    sites[3, :20] = 1
    sites[3, 50] = -1                   # one missing haplotype: dropped
    sites[4, :] = 1                     # fixed: dropped
    assert h12.keep_sites(sites, 0.01).tolist() == [True, False, True, False, False]


def test_validation_refuses_a_minimum_frequency_above_one_half():
    from moira.config import ConfigError
    with pytest.raises(ConfigError, match="min_maf"):
        h12.validate({"params": {"h12": {"min_maf": 0.6}}, "genome": {"chromosomes": {}}})
