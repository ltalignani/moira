"""Site reconciliation between the phased VCF and the raw biallelic stage."""
from moira.haplotypes import reconcile


def test_a_phased_site_is_kept_only_when_position_ref_and_alt_agree():
    raw = [(10, "A", "G"), (20, "C", "T"), (30, "G", "A"), (40, "T", "C"), (60, "A", "C")]
    phased = [(5, "A", "G"),     # absent from the raw stage
              (10, "A", "G"),    # kept
              (20, "C", "G"),    # alternate allele differs
              (30, "A", "G"),    # alleles swapped
              (30, "G", "A"),    # second record at the same position: kept
              (50, "C", "CT"),   # indel at a position absent from the raw stage
              (60, "A", "C")]    # kept
    counts = {}
    keep = list(reconcile(iter(phased), iter(raw), counts))
    assert keep == [False, True, False, False, True, False, True]
    assert counts == {"kept": 3, "absent_from_raw": 2, "allele_mismatch": 2, "raw_only": 1}


def test_raw_sites_after_the_last_phased_site_count_as_raw_only():
    counts = {}
    assert list(reconcile(iter([(1, "A", "C")]), iter([(1, "A", "C"), (2, "A", "C"), (3, "G", "T")]), counts)) == [True]
    assert counts == {"kept": 1, "absent_from_raw": 0, "allele_mismatch": 0, "raw_only": 2}


def test_no_raw_site():
    counts = {}
    assert list(reconcile(iter([(1, "A", "C")]), iter([]), counts)) == [False]
    assert counts == {"kept": 0, "absent_from_raw": 1, "allele_mismatch": 0, "raw_only": 0}
