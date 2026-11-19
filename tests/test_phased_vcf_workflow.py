"""Optional phased VCF through the workflow, on a dataset derived from the
synthetic one: an unphased raw VCF (every '|' turned into '/') and a phased VCF
built from the synthetic haplotypes, one file per chromosome (chr1 as BCF, chr2
as bgzipped VCF), variants only, without chr3, without two popA samples, with a
few sites whose alleles are swapped, a few sites absent from the raw VCF and a
few unphased calls past the bounded input-check scan. H12 and XP-EHH are
checked against an independent computation on the kept sites."""
import copy
import gzip
import json
import math
import subprocess
from pathlib import Path

import numpy as np
import pytest
import yaml

from dashboard_support import notes, overview_value
from moira.mask import load_bool_array, mask_bed
from moira.tables import read_tsv

LENGTH = 100_000
H12_WINDOW = 50
DROPPED = ("S01", "S02")  # popA samples missing from the phased VCF
PHASED_CHROMS = ("chr1", "chr2")
SCAN = 50  # input.check.scan_records: the unphased calls come later


def _sh(cmd: str) -> None:
    subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)


def _read_vcf(path: Path):
    """(sample names, records [chrom, pos, ref, alt, filter, [GT per sample]])."""
    names, recs = [], []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                names = f[9:]
                continue
            recs.append([f[0], int(f[1]), f[3], f[4], f[6], [x.split(":")[0] for x in f[9:]]])
    return names, recs


def _flip(gt: str) -> str:
    return gt.translate(str.maketrans("01", "10"))


def _write_phased(path: Path, chrom: str, names: list[str], recs: list) -> None:
    lines = ["##fileformat=VCFv4.2", *(f"##contig=<ID={c},length={LENGTH}>" for c in ("chr1", "chr2", "chr3")),
             '##FILTER=<ID=PASS,Description="All filters passed">',
             '##FILTER=<ID=LowQual,Description="Low quality">',
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names)]
    lines += [f"{chrom}\t{p}\t.\t{r}\t{a}\t.\t{flt}\t.\tGT\t" + "\t".join(g) for _c, p, r, a, flt, g in recs]
    plain = path.with_suffix(".txt")
    plain.write_text("\n".join(lines) + "\n")
    if path.suffix == ".bcf":
        _sh(f"bcftools view -Ob -o {path} {plain} && bcftools index -f {path}")
    else:
        _sh(f"bgzip -c {plain} > {path} && tabix -f -p vcf {path}")
    plain.unlink()


def _is_raw_biallelic(rec) -> bool:
    _c, _p, ref, alt, flt, gts = rec
    if flt not in ("PASS", ".") or len(ref) != 1 or len(alt) != 1 or alt in (".", "*"):
        return False
    alleles = [a for g in gts for a in g.replace("/", "|").split("|") if a != "."]
    return 0 < sum(a == "1" for a in alleles) < len(alleles)


@pytest.fixture(scope="module")
def derived(synthetic, tmp_path_factory):
    """Unphased raw VCF and phased VCF files; returns paths and the phased
    records written (with the reasons each is kept or left out)."""
    d = tmp_path_factory.mktemp("phased_ds")
    raw = d / "raw.unphased.vcf.gz"
    _sh(f"bcftools view {synthetic['vcf']} | sed '/^#/!s/|/\\//g' | bgzip -c > {raw} && tabix -p vcf {raw}")
    names, recs = _read_vcf(synthetic["vcf"])
    keep_cols = [i for i, n in enumerate(names) if n not in DROPPED]
    phased_names = [names[i] for i in keep_cols]
    raw_sites = {(r[0], r[1], r[2], r[3]) for r in recs if _is_raw_biallelic(r)}
    files, written = [], {}
    for k, chrom in enumerate(PHASED_CHROMS):
        out, swapped, absent, unphased = [], 0, 0, 0
        for r in (x for x in recs if x[0] == chrom):
            gts = [r[5][i] for i in keep_cols]
            ref, alt = r[2], r[3]
            if alt == ".":
                if absent < 3 and r[1] % 997 == 0:  # an invariant raw site given an alternate allele
                    alt = "ACGT"[("ACGT".index(ref) + 1) % 4]
                    gts = ["0|1"] + ["0|0"] * (len(gts) - 1)
                    absent += 1
                else:
                    continue
            elif (chrom, r[1], ref, alt) in raw_sites and len(out) > 20 and swapped < 3 and r[1] % 7 == 0:
                ref, alt, gts = alt, ref, [_flip(g) for g in gts]
                swapped += 1
            elif (chrom, r[1], ref, alt) in raw_sites and len(out) > 4 * SCAN and unphased < 2 \
                    and gts[5][1] == "|" and gts[5][0] != gts[5][2]:
                gts = [*gts[:5], gts[5].replace("|", "/"), *gts[6:]]
                unphased += 1
            out.append([chrom, r[1], ref, alt, r[4], gts])
        assert swapped == 3 and absent == 3 and unphased == 2
        path = d / (f"phased.{chrom}.bcf" if k == 0 else f"phased.{chrom}.vcf.gz")
        _write_phased(path, chrom, phased_names, out)
        files.append(path)
        written[chrom] = out
    return {"raw": raw, "files": files, "names": phased_names, "records": written, "raw_sites": raw_sites,
            "dir": d}


def make_cfg(tmp_path, synthetic, derived, analyses=("h12", "xpehh", "windowed_fst_dxy"), phased_vcf=True,
             raw_phased=False, raw=None, **extra):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["input"]["vcf"] = {"files": [str(raw or derived["raw"])], "sites": "all", "phased": raw_phased}
    if phased_vcf:
        cfg["input"]["phased_vcf"] = {"files": [str(f) for f in derived["files"]]}
    cfg["input"]["check"] = {"scan_records": SCAN}
    cfg["analyses"] = list(analyses)
    cfg["params"] = {"h12": {"window_snps": H12_WINDOW}, "windowed_fst_dxy": {"window_snps": 60, "step_snps": 30}}
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    cfg["dashboard"] = False
    cfg.update(extra)
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return cfg, path


def results(cfg) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"]


@pytest.fixture(scope="module")
def full(run_snakemake, synthetic, derived, tmp_path_factory):
    cfg, path = make_cfg(tmp_path_factory.mktemp("phased_run"), synthetic, derived, dashboard=True)
    res = run_snakemake(path)
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg, results(cfg), res.stdout + res.stderr


def members(synthetic, group):
    meta = [line.split("\t") for line in synthetic["metadata"].read_text().splitlines()[1:]]
    return [m[0] for m in meta if m[1] == group and m[0] not in DROPPED]


def kept_haplotypes(cfg, synthetic, derived, chrom, groups, mask_of):
    """(positions, haplotypes per group) of the phased records kept: same
    position, REF and ALT as a raw biallelic PASS SNP, inside the mask; unphased
    calls missing (-1)."""
    cols = {g: [derived["names"].index(s) for s in members(synthetic, g)] for g in groups}
    mask = load_bool_array(mask_bed(cfg, mask_of, chrom), LENGTH, chrom)
    pos, haps = [], {g: [] for g in groups}
    for c, p, ref, alt, _flt, gts in derived["records"][chrom]:
        if (c, p, ref, alt) not in derived["raw_sites"] or not mask[p - 1]:
            continue
        pos.append(p)
        for g in groups:
            haps[g].append([-1 if "/" in gts[i] or a == "." else int(a)
                            for i in cols[g] for a in (gts[i][0], gts[i][2])])
    return np.array(pos), {g: np.array(h) for g, h in haps.items()}


def test_h12_runs_from_the_phased_vcf_on_the_kept_sites(full, synthetic, derived):
    import allel2

    cfg, out, _ = full
    for g in ("popA", "popB", "popC"):
        expected = []
        for chrom in PHASED_CHROMS:
            pos, h = kept_haplotypes(cfg, synthetic, derived, chrom, [g], g)
            h = h[g]
            n = h.shape[1]
            alt = (h == 1).sum(axis=1)
            k = (h >= 0).all(axis=1) & (np.minimum(alt, n - alt) / n >= 0.01)
            pos, h = pos[k], h[k]
            for lo in range(0, len(pos) - H12_WINDOW + 1, H12_WINDOW):
                expected.append((chrom, pos[lo], pos[lo + H12_WINDOW - 1],
                                 allel2.garud_h(h[lo:lo + H12_WINDOW])[1]))
        rows = read_tsv(out / "selection" / "h12" / f"{g}.h12.tsv")
        assert len(rows) == len(expected) > 3
        for r, (chrom, start, end, h12) in zip(rows, expected):
            assert (r["chrom"], int(r["start"]), int(r["end"])) == (chrom, start, end)
            assert float(r["h12"]) == pytest.approx(h12, rel=1e-9)


def test_xpehh_runs_from_the_phased_vcf_on_the_kept_sites(full, synthetic, derived):
    import allel2

    cfg, out, _ = full
    for a, b in (("popA", "popB"), ("popB", "popC")):
        exp_pos, exp_raw = [], []
        for chrom in PHASED_CHROMS:
            pos, h = kept_haplotypes(cfg, synthetic, derived, chrom, [a, b], "global")
            h_a, h_b = h[a], h[b]
            n = h_a.shape[1] + h_b.shape[1]
            alt = (h_a == 1).sum(axis=1) + (h_b == 1).sum(axis=1)
            k = (h_a >= 0).all(axis=1) & (h_b >= 0).all(axis=1) & (np.minimum(alt, n - alt) > math.floor(0.05 * n))
            score = allel2.xpehh(h_a[k], h_b[k], pos[k], min_ehh=0.05, include_edges=True,
                                 gap_scale=None, max_gap=None, use_threads=False)
            exp_pos += [(chrom, int(p)) for p in pos[k]]
            exp_raw.append(score)
        rows = read_tsv(out / "selection" / "xpehh" / f"{a}_vs_{b}.xpehh.tsv")
        assert [(r["chrom"], int(r["pos"])) for r in rows] == exp_pos
        got = np.array([float(r["xpehh_raw"]) if r["xpehh_raw"] != "" else np.nan for r in rows])
        assert np.allclose(got, np.concatenate(exp_raw), equal_nan=True)


def test_sites_left_out_are_counted_by_reason(full, derived):
    _, out, _ = full
    rows = {r["chrom"]: r for r in read_tsv(out / "prep" / "phased_vcf" / "reconciliation.tsv")}
    assert set(rows) == set(PHASED_CHROMS)
    for chrom in PHASED_CHROMS:
        recs = derived["records"][chrom]
        raw_pos = {(p, r, a) for c, p, r, a in derived["raw_sites"] if c == chrom}
        positions = {p for p, _r, _a in raw_pos}
        kept = sum((p, r, a) in raw_pos for _c, p, r, a, _f, _g in recs)
        mismatch = sum(p in positions and (p, r, a) not in raw_pos for _c, p, r, a, _f, _g in recs)
        absent = sum(p not in positions for _c, p, _r, _a, _f, _g in recs)
        phased_pos = {p for _c, p, *_ in recs}
        assert int(rows[chrom]["kept"]) == kept
        assert int(rows[chrom]["allele_mismatch"]) == mismatch >= 3
        assert int(rows[chrom]["absent_from_raw"]) == absent >= 3
        assert int(rows[chrom]["raw_only"]) == len(positions - phased_pos)
        assert int(rows[chrom]["unphased_calls"]) == 2
    for job_log in (out / "logs" / "selection_h12_scan" / "popA.chr1.log",
                    out / "logs" / "selection_xpehh_compute" / "popA_vs_popB.chr2.log"):
        assert f"{rows[job_log.stem.split('.')[1]]['allele_mismatch']} allele mismatch" in job_log.read_text()


def test_missing_samples_and_chromosome_are_reported_and_chr3_left_out(full):
    _, out, log = full
    assert "S01" in log and "S02" in log and "phased VCF" in log
    assert "chr3" in log
    for table in [*(out / "selection" / "h12").glob("*.h12.tsv"), *(out / "selection" / "xpehh").glob("*.xpehh.tsv")]:
        assert "chr3" not in {r["chrom"] for r in read_tsv(table)}
    windowed = read_tsv(out / "selection" / "windowed_fst_dxy" / "popA_vs_popB.windowed_fst_dxy.tsv")
    assert "chr3" in {r["chrom"] for r in windowed}


def test_input_check_report_and_dashboard_mention_the_phased_vcf(full, derived):
    _, out, _ = full
    report = json.loads((out / "prep" / "input_check" / "report.json").read_text())
    section = report["phased_vcf"]
    assert section["files"] == [str(f) for f in derived["files"]]
    assert section["chromosomes"] == list(PHASED_CHROMS)
    assert section["missing_chromosomes"] == ["chr3"]
    assert section["samples_missing"] == list(DROPPED)
    page = (out / "dashboard.html").read_text()
    assert "Phased VCF" in page
    assert overview_value(page, "Haplotype source") == "phased VCF"
    for analysis in ("h12", "xpehh"):
        assert notes(page, analysis)[0] == "Haplotypes from: phased VCF", analysis
    assert "reconciliation" in page


def test_group_under_the_minimum_size_after_missing_samples_is_skipped(run_snakemake, synthetic, derived, tmp_path):
    _, path = make_cfg(tmp_path, synthetic, derived, analyses=("h12", "xpehh", "fst"), min_group_size=9)
    res = run_snakemake(path, "-n")
    assert res.returncode == 0, res.stdout + res.stderr
    log = res.stdout + res.stderr
    assert "group 'popA' has 8 samples in the phased VCF" in log
    assert "popA.h12.tsv" not in res.stdout and "popB.h12.tsv" in res.stdout
    assert "popA_vs_popB.xpehh.tsv" not in res.stdout and "popB_vs_popC.xpehh.tsv" in res.stdout
    assert "popA_vs_popB" in res.stdout  # Fst keeps popA


def test_without_phased_haplotypes_both_analyses_are_skipped(run_snakemake, synthetic, derived, tmp_path):
    _, path = make_cfg(tmp_path, synthetic, derived, phased_vcf=False)
    res = run_snakemake(path, "-n")
    assert res.returncode == 0, res.stdout + res.stderr
    log = res.stdout + res.stderr
    assert "h12 needs a phased VCF" in log and "xpehh needs a phased VCF" in log
    assert "selection_h12_scan" not in res.stdout and "selection_xpehh_compute" not in res.stdout


def test_the_phased_vcf_takes_precedence_over_a_raw_vcf_declared_phased(run_snakemake, synthetic, derived, tmp_path):
    _, path = make_cfg(tmp_path, synthetic, derived, raw=synthetic["vcf"], raw_phased=True)
    res = run_snakemake(path, "-n")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "stage_phased_vcf" in res.stdout


def _phased_variant(derived, d: Path, edit) -> list[Path]:
    """Copies of the phased files, `edit(chrom, records)` applied."""
    out = []
    for f, chrom in zip(derived["files"], PHASED_CHROMS):
        recs = edit(chrom, copy.deepcopy(derived["records"][chrom]))
        p = d / f.name
        _write_phased(p, chrom, derived["names"], recs)
        out.append(p)
    return out


def test_an_unphased_genotype_in_the_phased_vcf_fails_the_input_check(run_snakemake, synthetic, derived, tmp_path):
    def unphase_first(_chrom, recs):
        gts = recs[0][5]
        i = next(i for i, g in enumerate(gts) if "|" in g and "." not in g)
        gts[i] = gts[i].replace("|", "/")
        return recs

    files = _phased_variant(derived, tmp_path, unphase_first)
    cfg, path = make_cfg(tmp_path, synthetic, derived)
    cfg["input"]["phased_vcf"]["files"] = [str(f) for f in files]
    path.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(path, str(results(cfg) / "prep" / "input_check" / "report.json"))
    assert res.returncode != 0
    assert "unphased genotypes ('/')" in res.stdout + res.stderr and "phased VCF" in res.stdout + res.stderr


def test_the_phased_vcf_is_checked_even_when_the_raw_vcf_has_a_problem(run_snakemake, synthetic, derived, tmp_path):
    def unphase_first(_chrom, recs):
        gts = recs[0][5]
        i = next(i for i, g in enumerate(gts) if "|" in g and "." not in g)
        gts[i] = gts[i].replace("|", "/")
        return recs

    files = _phased_variant(derived, tmp_path, unphase_first)
    manifest = tmp_path / "checksums.txt"
    manifest.write_text("0" * 64 + "  other.vcf.gz\n")
    cfg, path = make_cfg(tmp_path, synthetic, derived)
    cfg["input"]["phased_vcf"]["files"] = [str(f) for f in files]
    cfg["input"]["vcf"]["checksums"] = str(manifest)
    path.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(path, str(results(cfg) / "prep" / "input_check" / "report.json"))
    assert res.returncode != 0
    log = res.stdout + res.stderr
    assert "checksum manifest has no entry" in log
    assert "unphased genotypes ('/') were found in the phased VCF" in log


def test_a_chromosome_split_over_two_phased_files_is_refused(run_snakemake, synthetic, derived, tmp_path):
    extra = tmp_path / "extra.chr1.vcf.gz"
    _write_phased(extra, "chr1", derived["names"], derived["records"]["chr1"][-5:])
    cfg, path = make_cfg(tmp_path, synthetic, derived)
    cfg["input"]["phased_vcf"]["files"].append(str(extra))
    path.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(path, str(results(cfg) / "prep" / "input_check" / "report.json"))
    assert res.returncode != 0
    assert "chr1" in res.stdout + res.stderr and "more than one phased VCF" in res.stdout + res.stderr
