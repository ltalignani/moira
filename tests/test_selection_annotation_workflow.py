"""Selection annotation through the workflow on the synthetic dataset (phased),
with H12, XP-EHH, BayPass (real binary, MOIRA_BAYPASS) and the real snpEff on a
toy GFF3; plus the module with H12 alone (no intersection) and the config checks."""
import os
import shutil
from pathlib import Path

import numpy as np
import pytest
import yaml

from moira.tables import read_tsv

BAYPASS = shutil.which(os.environ.get("MOIRA_BAYPASS", ""))
MISSING_TOOLS = BAYPASS is None or shutil.which("snpEff") is None
needs_tools = pytest.mark.skipif(MISSING_TOOLS, reason="needs MOIRA_BAYPASS and snpEff on the PATH")
GROUPS = ("popA", "popB", "popC")
CONTRASTS = ("popA_vs_popB", "popA_vs_popC", "popB_vs_popC")
CHROMS = ("chr1", "chr2", "chr3")
GENE_STEP, GENE_LEN = 7_000, 2_000  # one gene every 7 kb on each 100 kb chromosome
PCT = 95


def toy_genes() -> list[tuple[str, int, int, str]]:
    return [(c, s, s + GENE_LEN - 1, f"{c.upper()}G{k:02d}")
            for c in CHROMS for k, s in enumerate(range(1_000, 100_000 - GENE_LEN, GENE_STEP))]


def write_gff(path: Path) -> Path:
    lines = ["##gff-version 3\n"]
    for c, s, e, g in toy_genes():
        lines += [f"{c}\ttoy\tgene\t{s}\t{e}\t.\t+\t.\tID=gene:{g};biotype=protein_coding\n",
                  f"{c}\ttoy\tmRNA\t{s}\t{e}\t.\t+\t.\tID=transcript:{g}-RA;Parent=gene:{g}\n",
                  f"{c}\ttoy\texon\t{s}\t{e}\t.\t+\t.\tParent=transcript:{g}-RA\n"]
    lines.append("chr1\ttoy\tgene\t99000\t99500\t.\t+\t.\tID=gene:NOTX;biotype=ncRNA\n")  # no transcript
    path.write_text("".join(lines))
    return path


def make_cfg(tmp_path, dataset, analyses, annotation=True, dashboard=False, **params):
    cfg = yaml.safe_load(dataset["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["input"]["vcf"]["phased"] = True
    tmp_path.mkdir(parents=True, exist_ok=True)
    if annotation:
        cfg["input"]["annotation"] = str(write_gff(tmp_path / "genes.gff3"))
    cfg["analyses"] = list(analyses)
    cfg["tools"] = {"baypass": BAYPASS or "baypass"}
    cfg["params"] = {"h12": {"window_snps": 50},
                     "baypass": {"threads": 1, "nval": 50, "thin": 2, "burnin": 100, "npilot": 2,
                                 "pilotlength": 50, "omega_thin_bp": 200, "snps_per_job": 1000},
                     "selection_annotation": {"percentiles": dict.fromkeys(("h12", "xpehh", "xtxst", "c2"), PCT),
                                              **params}}
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    cfg["dashboard"] = dashboard
    path = tmp_path / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return cfg, path


def sel(cfg) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "selection"


def read_list(path: Path) -> list[str]:
    return path.read_text().splitlines()


@pytest.fixture(scope="module")
def full(run_snakemake, synthetic, tmp_path_factory):
    if MISSING_TOOLS:
        pytest.skip("needs MOIRA_BAYPASS and snpEff on the PATH")
    cfg, path = make_cfg(tmp_path_factory.mktemp("annot"), synthetic,
                         ["h12", "xpehh", "baypass", "selection_annotation"])
    res = run_snakemake(path)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg, sel(cfg)


@needs_tools
def test_thresholds_are_the_pooled_percentiles_of_the_scans(full):
    _, out = full
    h12 = [float(r["h12"]) for g in GROUPS for r in read_tsv(out / "h12" / f"{g}.h12.tsv")]
    xp = [abs(float(r["xpehh"])) for c in CONTRASTS for r in read_tsv(out / "xpehh" / f"{c}.xpehh.tsv")
          if r["xpehh"] != ""]
    xtx = [float(r["XtXst"]) for r in read_tsv(out / "baypass" / "xtx.tsv")]
    c2 = [abs(float(r["C2"])) for c in CONTRASTS for r in read_tsv(out / "baypass" / f"{c}.c2.tsv")]
    report = {r["statistic"]: r for r in read_tsv(out / "annotation" / "thresholds.tsv")}
    for stat, values in (("h12", h12), ("xpehh", xp), ("xtxst", xtx), ("c2", c2)):
        r = report[stat]
        assert float(r["threshold"]) == pytest.approx(np.percentile(values, PCT), rel=1e-9)
        assert int(r["n_values"]) == len(values) and float(r["percentile"]) == PCT
        assert int(r["n_outliers"]) == sum(v >= float(r["threshold"]) for v in values)
    assert report["h12"]["scope"] == "pooled over groups" and report["c2"]["scope"] == "pooled over contrasts"
    assert report["xpehh"]["peak_spacing"] == "200000"  # applied to xpehh_peaks.tsv
    assert all(report[s]["peak_spacing"] == "" for s in ("h12", "xtxst", "c2"))


@needs_tools
def test_outliers_are_annotated_with_the_nearest_toy_genes(full):
    _, out = full
    ann = out / "annotation"
    genes = {g for *_, g in toy_genes()}
    h12 = read_tsv(ann / "h12_outliers.tsv")
    assert list(h12[0]) == ["group", "chrom", "start", "end", "h12", "gene", "distance"]
    assert h12 and {r["gene"] for r in h12} <= genes
    for r in h12:  # a window overlapping a gene has that gene at distance 0
        s, e = int(r["start"]), int(r["end"])
        overlapping = {g for c, gs, ge, g in toy_genes() if c == r["chrom"] and gs <= e and ge >= s}
        if overlapping:
            rows = [x for x in h12 if (x["group"], x["chrom"], x["start"]) == (r["group"], r["chrom"], r["start"])]
            assert overlapping <= {x["gene"] for x in rows} and r["distance"] == "0"
    xp = read_tsv(ann / "xpehh_outliers.tsv")
    assert list(xp[0]) == ["contrast", "chrom", "pos", "xpehh", "gene", "distance"]
    peaks = read_tsv(ann / "xpehh_peaks.tsv")
    assert peaks and {(r["contrast"], r["pos"]) for r in peaks} <= {(r["contrast"], r["pos"]) for r in xp}
    for c in CONTRASTS:
        for chrom in CHROMS:
            # 200 kb spacing on 100 kb chromosomes: at most one peak, the strongest outlier
            mine = [r for r in xp if (r["contrast"], r["chrom"]) == (c, chrom)]
            pos = {r["pos"] for r in peaks if (r["contrast"], r["chrom"]) == (c, chrom)}
            assert len(pos) == (1 if mine else 0)
            if mine:
                assert pos == {max(mine, key=lambda r: abs(float(r["xpehh"])))["pos"]}
    assert read_tsv(ann / "xtxst_outliers.tsv") and read_tsv(ann / "c2_outliers.tsv")


@needs_tools
def test_gene_lists_per_contrast_intersection_union_and_background(full):
    _, out = full
    lists = out / "gene_lists"
    expected = {*(f"{g}.h12" for g in GROUPS),
                *(f"{c}.{m}" for c in CONTRASTS for m in ("h12", "xpehh", "baypass", "intersection")),
                "baypass_xtxst", "union", "background"}
    assert {p.stem for p in lists.glob("*.txt")} == expected
    assert read_list(lists / "background.txt") == sorted([g for *_, g in toy_genes()] + ["NOTX"])
    ann = out / "annotation"
    h12 = read_tsv(ann / "h12_outliers.tsv")
    for c in CONTRASTS:
        a, b = c.split("_vs_")
        assert read_list(lists / f"{c}.h12.txt") == sorted({r["gene"] for r in h12 if r["group"] in (a, b)} - {""})
        sets = [set(read_list(lists / f"{c}.{m}.txt")) for m in ("h12", "xpehh", "baypass")]
        assert read_list(lists / f"{c}.intersection.txt") == sorted(sets[0] & sets[1] & sets[2])
    every = set()
    for p in lists.glob("*.txt"):
        members = read_list(p)
        assert members == sorted(set(members)) and all(m and "\t" not in m and m != "gene" for m in members)
        if p.stem != "background":
            every |= set(members)
    assert set(read_list(lists / "union.txt")) == every and every


def test_module_with_h12_alone_annotates_without_intersection(run_snakemake, synthetic, tmp_path):
    if shutil.which("snpEff") is None:
        pytest.skip("snpEff not on the PATH")
    cfg, path = make_cfg(tmp_path, synthetic, ["h12", "selection_annotation"], dashboard=True)
    res = run_snakemake(path)
    assert res.returncode == 0, res.stdout + res.stderr
    out = sel(cfg)
    assert {p.stem for p in (out / "gene_lists").glob("*.txt")} == {*(f"{g}.h12" for g in GROUPS), "union",
                                                                     "background"}
    report = {r["statistic"]: r for r in read_tsv(out / "annotation" / "thresholds.tsv")}
    assert report["h12"]["threshold"] != "" and report["xpehh"]["note"] == "analysis xpehh did not run"
    assert report["c2"]["note"] == "analysis baypass did not run" and report["c2"]["threshold"] == ""
    assert "no three-way intersection" in res.stderr
    page = (out.parent / "dashboard.html").read_text()
    assert "Selection outliers, nearest genes and gene lists" in page and "thresholds" in page
    assert "no three-way intersection" in page


def test_module_is_off_unless_enabled(run_snakemake, synthetic, tmp_path):
    _, path = make_cfg(tmp_path, synthetic, ["h12"])
    res = run_snakemake(path, "-n")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "selection_annotation" not in res.stdout


def test_module_needs_an_annotation_and_a_scan(run_snakemake, synthetic, tmp_path):
    _, path = make_cfg(tmp_path / "a", synthetic, ["h12", "selection_annotation"], annotation=False)
    res = run_snakemake(path, "-n")
    assert res.returncode != 0 and "requires input.annotation" in res.stdout + res.stderr
    _, path = make_cfg(tmp_path / "b", synthetic, ["windowed_fst_dxy", "selection_annotation"])
    res = run_snakemake(path, "-n")
    assert res.returncode != 0
    assert "requires at least one of the analyses h12, xpehh, baypass" in res.stdout + res.stderr
