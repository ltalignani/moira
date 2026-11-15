"""GONE2's robustness statistic G = n·sqrt(theta)/Ne (Santiago et al. 2020,
supplementary section 11), checked by hand on a fabricated run. Through the
workflow it is observed in test_gone2.py and test_gone2_real.py."""
import pytest

from moira.gone2 import reliability, run_g

STATS = """# (GONE v2.0)
# Number of individuals included in the analysis:
10
# Effective Number of individuals for correlations (corrected for missing genotypes):
10.0000
# Number of markers in the input file:
5000
"""
# c_bin -> generation round(1 / (2c)): 0.05 -> 10, 0.0496 -> 10 (summed), 0.01 -> 50,
# 0.004 -> 125, 0.002 -> 250 (beyond GONE2's 150 generations: no Ne, no G)
D2 = """c_bin\tnumber_of_SNP_pairs\tObserved_d2\tPredicted_d2
0.05000000\t2000\t0.1\t0.1
0.04960000\t500\t0.1\t0.1
0.01000000\t250000\t0.1\t0.1
0.00400000\t25000000\t0.1\t0.1
0.00200000\t99\t0.1\t0.1
"""
NE = "Generation\tNe_diploids\n" + "".join(f"{g}\t100.0\n" for g in range(1, 151))


@pytest.fixture
def fabricated_run(tmp_path):
    for kind, text in (("STATS", STATS), ("d2", D2), ("Ne", NE)):
        (tmp_path / f"run_GONE2_{kind}").write_text(text)
    return tmp_path


def test_g_by_hand_on_a_fabricated_run(fabricated_run):
    rows = run_g({"params": {}}, fabricated_run)
    # G = 10 * sqrt(theta) / 100: theta 2500 -> 5, 250000 -> 50, 25000000 -> 500
    assert [(r["generation"], r["theta"], r["n"], r["ne"]) for r in rows] == [
        (10, 2500, 10.0, 100.0), (50, 250000, 10.0, 100.0), (125, 25000000, 10.0, 100.0)]
    assert [r["g"] for r in rows] == pytest.approx([5.0, 50.0, 500.0])


def test_reliability_classes_from_the_thresholds():
    assert [reliability(g, [10, 100]) for g in (5.0, 10.0, 50.0, 100.0, 500.0)] == [
        "low", "minimal", "minimal", "good", "good"]

