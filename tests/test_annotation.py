"""Selection annotation (moira.annotation): pooled percentile thresholds, outliers,
XP-EHH peaks, snpEff closest output and gene lists, on small hand-made tables."""
import gzip

import pytest

from moira import annotation as an
from moira.config import ConfigError


def h12_tables():
    # 10 windows over two groups; sorted values 1..8, 9.5, 10: pooled 80th percentile
    # (linear, rank 7.2) = 8 + 0.2 * 1.5 = 8.3
    rows = [{"group": g, "chrom": "chr1", "start": str(i * 100 + 1), "end": str(i * 100 + 90), "h12": str(v)}
            for i, (g, v) in enumerate([("A", 1), ("A", 2), ("A", 3), ("A", 10), ("A", 5),
                                        ("B", 6), ("B", 7), ("B", 8), ("B", 9.5), ("B", 4)])]
    return {g: [r for r in rows if r["group"] == g] for g in ("A", "B")}


def test_threshold_is_the_pooled_percentile_and_outliers_reach_it():
    report, out = an.outliers("h12", h12_tables(), 80)
    assert report["threshold"] == pytest.approx(8.3)
    assert (report["n_values"], report["n_outliers"], report["scope"]) == (10, 2, "pooled over groups")
    assert [(o["scope"], o["value"], o["start"], o["end"]) for o in out] == [("A", 10.0, 301, 390),
                                                                            ("B", 9.5, 801, 890)]


def test_xpehh_and_c2_thresholds_use_absolute_values_but_keep_the_sign():
    rows = [{"contrast": "A_vs_B", "chrom": "chr1", "pos": str(p), "xpehh": v}
            for p, v in [(10, "-5"), (20, "1"), (30, "2"), (40, ""), (50, "4")]]
    report, out = an.outliers("xpehh", {"A_vs_B": rows}, 75)  # |x| = 5,1,2,4 -> p75 = 4.25
    assert report["threshold"] == pytest.approx(4.25) and report["n_values"] == 4
    assert [(o["start"], o["end"], o["value"]) for o in out] == [(10, 10, -5.0)]


def test_no_value_gives_no_threshold_and_no_outlier():
    report, out = an.outliers("xtxst", {"all": []}, 99)
    assert report["threshold"] is None and report["n_values"] == 0 and out == []


def test_peaks_are_the_strongest_outliers_at_least_the_spacing_apart():
    def o(chrom, pos, v, contrast="A_vs_B"):
        return {"statistic": "xpehh", "scope": contrast, "chrom": chrom, "start": pos, "end": pos, "value": v}
    outl = [o("chr1", 100_000, 3.0), o("chr1", 250_000, -4.0), o("chr1", 450_000, 3.5),
            o("chr1", 460_000, 3.9), o("chr2", 100_000, 3.1), o("chr1", 120_000, 5.0, "A_vs_C")]
    peaks = an.peaks(outl, 200_000)
    assert [(p["scope"], p["chrom"], p["start"]) for p in peaks] == [
        ("A_vs_B", "chr1", 250_000), ("A_vs_B", "chr1", 460_000), ("A_vs_B", "chr2", 100_000),
        ("A_vs_C", "chr1", 120_000)]


def test_closest_keeps_every_gene_at_the_minimal_distance_and_strips_the_gene_prefix():
    lines = [  # recorded from snpEff 5.4c closest -bed
        ("1\t1500\t1501\t0;0;Exon:1:1:RETAINED,Transcript:transcript:TA1:protein_coding,"
         "Gene:gene:GENEA:protein_coding;Transcript:transcript:TA1:protein_coding,Gene:gene:GENEA:protein_coding"),
        ("1\t5000\t5001\t1;0;Downstream,Transcript:transcript:TA1:protein_coding,Gene:gene:GENEA:protein_coding;"
         "Downstream,Transcript:transcript:TB1:protein_coding,Gene:gene:GENEB:protein_coding"),
        "2L\t19000\t19001\t2;12001;Downstream,Transcript:AGAP000001-RA:protein_coding,Gene:AGAP000001:protein_coding",
        "2L\t100\t101\t3",
    ]
    assert an.parse_closest(lines) == {0: (0, ["GENEA"]), 1: (0, ["GENEA", "GENEB"]),
                                       2: (12001, ["AGAP000001"]), 3: (None, [])}


def test_background_is_every_gene_of_the_gff3(tmp_path):
    gff = tmp_path / "a.gff3.gz"
    with gzip.open(gff, "wt") as fh:
        fh.write("##gff-version 3\n"
                 "2L\ts\tgene\t1\t9\t.\t+\t.\tID=gene:AGAP2;biotype=ncRNA\n"
                 "2L\ts\tmRNA\t1\t9\t.\t+\t.\tID=transcript:T1;Parent=gene:AGAP2\n"
                 "2L\ts\tgene\t20\t29\t.\t+\t.\tID=AGAP1\n"
                 "##FASTA\n>2L\nACGT\n")
    assert an.gff_genes(gff) == ["AGAP1", "AGAP2"]


def test_list_names_follow_the_methods_that_ran():
    names = an.list_names(h12_groups=["A", "B", "C"], xpehh_contrasts=["A_vs_B", "B_vs_C"],
                          baypass_contrasts=["A_vs_B", "A_vs_C", "B_vs_C"])
    assert names == ["A.h12", "B.h12", "C.h12",
                     "A_vs_B.h12", "A_vs_B.xpehh", "A_vs_B.baypass", "A_vs_B.intersection",
                     "A_vs_C.h12", "A_vs_C.baypass",
                     "B_vs_C.h12", "B_vs_C.xpehh", "B_vs_C.baypass", "B_vs_C.intersection",
                     "baypass_xtxst", "union", "background"]
    assert an.list_names(h12_groups=["A"], xpehh_contrasts=[], baypass_contrasts=[]) == [
        "A.h12", "union", "background"]


def test_gene_lists_per_contrast_intersection_and_union():
    genes = {  # (statistic, scope) -> genes of its outliers
        ("h12", "A"): {"g1", "g2"}, ("h12", "B"): {"g3"},
        ("xpehh", "A_vs_B"): {"g1", "g3", "g4"},
        ("c2", "A_vs_B"): {"g1", "g3", "g5"}, ("xtxst", "all"): {"g6"},
    }
    lists = an.gene_lists(genes, ["A", "B"], ["A_vs_B"], ["A_vs_B"], background=["g0", "g1"])
    assert lists["A_vs_B.h12"] == ["g1", "g2", "g3"]
    assert lists["A_vs_B.intersection"] == ["g1", "g3"]
    assert lists["baypass_xtxst"] == ["g6"]
    assert lists["union"] == ["g1", "g2", "g3", "g4", "g5", "g6"]
    assert lists["background"] == ["g0", "g1"]


def test_percentiles_merge_with_defaults_and_are_checked():
    cfg = {"analyses": ["h12", "selection_annotation"], "genome": {"chromosomes": {"chr1": {"type": "autosome"}}},
           "params": {"selection_annotation": {"percentiles": {"c2": 95}}}}
    assert an.percentiles(cfg) == {"h12": 99, "xpehh": 99, "xtxst": 99, "c2": 95}
    an.validate(cfg)
    cfg["params"]["selection_annotation"] = {"percentiles": {"fst": 99, "h12": 0}, "peak_spacing": -1}
    with pytest.raises(ConfigError) as exc:
        an.validate(cfg)
    msg = str(exc.value)
    assert "unknown statistic 'fst'" in msg and "percentiles.h12" in msg and "peak_spacing" in msg
