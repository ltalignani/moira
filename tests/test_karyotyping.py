"""Inversion karyotyping: the three-class split of PC1 (k-means, k=3), on
fabricated PC1 values."""
import random

import numpy as np
import pytest

from moira.karyotyping import KARYOTYPES, classify, in_inversion


def test_three_clear_clusters_are_found_and_numbered_by_increasing_pc1():
    pc1 = [5.2, -5.0, 0.1, -4.9, 4.8, -0.1, -5.1, 0.0]
    assert classify(pc1) == [2, 0, 1, 0, 2, 1, 0, 1]
    assert [KARYOTYPES[c] for c in (0, 1, 2)] == ["homozygous_low_PC1", "heterozygous", "homozygous_high_PC1"]


def test_unbalanced_classes_are_found():
    # one sample of the rare homozygous class, most samples in the common one
    pc1 = [-3.0] * 12 + [-2.9, -3.1] + [1.0, 1.2, 0.9] + [6.0]
    assert classify(pc1) == [0] * 14 + [1] * 3 + [2]


def test_the_split_minimises_the_within_class_sum_of_squares():
    # 30 alone; 0..7 evenly spaced split in halves: sums of squares 5 + 5 = 10,
    # against 2 + 10 = 12 for 3 + 5 points and more for any other cut
    pc1 = [0, 1, 2, 3, 4, 5, 6, 7, 30]
    assert classify(pc1) == [0, 0, 0, 0, 1, 1, 1, 1, 2]


def test_equal_values_always_share_a_class():
    pc1 = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 10.0]
    classes = classify(pc1)
    assert len({classes[i] for i in range(3)}) == 1 and len({classes[i] for i in range(3, 7)}) == 1
    assert sorted(set(classes)) == [0, 1, 2]


def test_the_classes_do_not_depend_on_the_sample_order():
    rng = random.Random(3)
    pc1 = [rng.gauss(m, 0.4) for m in (-4, 0, 4) for _ in range(15)]
    order = list(range(len(pc1)))
    rng.shuffle(order)
    shuffled = classify([pc1[i] for i in order])
    assert [shuffled[order.index(i)] for i in range(len(pc1))] == classify(pc1)


def test_fewer_than_three_distinct_values_cannot_be_split():
    with pytest.raises(ValueError, match="3 distinct"):
        classify([1.0, 1.0, 2.0, 2.0])


def test_the_region_holds_the_variants_from_start_to_end_inclusive():
    pos = np.array([99, 100, 101, 199, 200, 201])
    region = in_inversion(pos, {"name": "inv", "chrom": "chr1", "start": 100, "end": 200})
    assert pos[region].tolist() == [100, 101, 199, 200]
    assert pos[in_inversion(pos, {"name": "inv", "chrom": "chr1", "start": 300, "end": 400})].tolist() == []
