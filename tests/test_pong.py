"""Cluster colours aligned across K from pong's alignment files.

The files below are pong 1.5's output (verbose mode) for real OpenADMIXTURE runs
on the synthetic dataset. The expected slots were checked by hand against the Q
matrices: K3_F2_r2's Q3 correlates with K2_F1_r2's Q1 (r = 0.99), and K3_F1_r2's
Q2, Q3, Q1 with K3_F2_r2's Q1, Q2, Q3 (r = 0.98, 0.99, 1.00)."""
from moira.pong import cluster_slots

HEADER = "pong banner\n\n\nAlignment ...\nRuns are in order ...\n" + "=" * 61 + "\n"
ACROSS = HEADER + "\nK1_F1_r1\t1\t1\t1\nK2_F1_r2\t1\t2\t2\nK3_F2_r2\t3\t1\t2"
PER_K = HEADER + """

______________________________________ K=1

K1_F1_r1\t1\t*
K1_F2_r1\t1

______________________________________ K=2

K2_F1_r2\t1\t2\t*
K2_F2_r1\t1\t2\t*
K2_F1_r1\t1\t2

______________________________________ K=3

K3_F2_r2\t1\t2\t3\t*
K3_F1_r2\t2\t3\t1\t*
K3_F1_r1\t1\t3\t2"""


def write(tmp_path, across=ACROSS):
    if across is not None:
        (tmp_path / "best_alignment_across_K.txt").write_text(across)
    (tmp_path / "best_alignment_per_K.txt").write_text(PER_K)
    return tmp_path


def test_each_cluster_takes_the_first_slot_of_its_major_mode_cluster(tmp_path):
    slots = cluster_slots(write(tmp_path), {1: "K1_F2_r1", 2: "K2_F1_r1", 3: "K3_F1_r2"})
    assert slots == {1: {1: 1}, 2: {1: 1, 2: 2}, 3: {1: 1, 2: 2, 3: 3}}


def test_a_major_mode_run_maps_through_the_alignment_across_k_alone(tmp_path):
    slots = cluster_slots(write(tmp_path), {3: "K3_F2_r2"})
    assert slots == {3: {3: 1, 1: 2, 2: 3}}


def test_with_a_single_k_slots_follow_the_major_mode_run(tmp_path):
    slots = cluster_slots(write(tmp_path, across=None), {3: "K3_F1_r1"})
    assert slots == {3: {1: 1, 3: 2, 2: 3}}
