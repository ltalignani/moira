"""Input check on the raw VCF(s): fail fast with every problem listed, and
write a report (JSON) plus the sample table used by later stages.

Heavy lifting is delegated to bcftools (streaming); genotype ploidy/phasing is
checked on a bounded scan of the first `scan_records` records per chromosome.
"""
from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

from .config import ConfigError
from .groups import (
    apply_rename,
    contrasts,
    derive_groups,
    policy_messages,
    read_exclusions,
    read_rename,
    read_table,
)
from .haplotypes import missing_chromosomes_message, missing_group_samples, missing_samples_message


def _run(cmd: list[str]) -> str:
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd)} failed: {res.stderr.strip()}")
    return res.stdout


def read_fai(path: Path) -> dict[str, int]:
    fai = Path(str(path) + ".fai")
    if not fai.is_file():
        raise ConfigError(f"reference index not found: {fai} (run samtools faidx)")
    return {l.split("\t")[0]: int(l.split("\t")[1]) for l in fai.read_text().splitlines() if l}


def chromosome_lengths(cfg: dict) -> dict[str, int]:
    """Length of every reference sequence, from the reference's .fai index."""
    return read_fai(Path(cfg["input"]["reference"]))


def _header_contigs(vcf: Path) -> dict[str, int | None]:
    out = {}
    for line in _run(["bcftools", "view", "-h", str(vcf)]).splitlines():
        m = re.match(r"##contig=<ID=([^,>]+)(?:,length=(\d+))?", line)
        if m:
            out[m.group(1)] = int(m.group(2)) if m.group(2) else None
    return out


def index_counts(vcf: Path) -> dict[str, int]:
    out = {}
    for line in _run(["bcftools", "index", "-s", str(vcf)]).splitlines():
        contig, _length, n = line.split("\t")
        out[contig] = int(n)
    return out


def _has_index(vcf: Path) -> bool:
    return any(Path(str(vcf) + ext).is_file() for ext in (".tbi", ".csi"))


def _scan_genotypes(vcf: Path, chrom: str, limit: int, seen: dict) -> None:
    proc = subprocess.Popen(["bcftools", "query", "-r", chrom, "-f", "[%GT\t]\n", str(vcf)],
                            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    try:
        _scan_lines(proc, vcf, chrom, limit, seen)
    finally:
        proc.kill()
        proc.stdout.close()
        proc.wait()


def _scan_lines(proc, vcf: Path, chrom: str, limit: int, seen: dict) -> None:
    n = 0
    for line in proc.stdout:
        n += 1
        for tok in line.rstrip("\n").split("\t"):
            if not tok or tok in {".", "./.", ".|.", ".|", "./"}:
                continue
            sep_phased, sep_unphased = "|" in tok, "/" in tok
            alleles = re.split(r"[/|]", tok)
            if len(alleles) != 2:
                if not seen.get("ploidy"):
                    seen["ploidy"] = f"{vcf.name}:{chrom} record {n}: genotype '{tok}'"
                continue
            if sep_phased:
                seen["phased"] = True
            if sep_unphased:
                seen["unphased"] = True
        if n >= limit:
            break


def _site_counts(vcf: Path, chroms: list[str]) -> dict[str, int]:
    c = {"variant": 0, "multiallelic": 0, "spanning_alleles": 0, "indels": 0, "dropped": 0}
    cmd = ["bcftools", "query", "-r", ",".join(chroms), "-i", 'ALT!="."', "-f", "%REF\t%ALT\n", str(vcf)]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    try:
        for line in proc.stdout:
            ref, alt = line.rstrip("\n").split("\t")
            alts = alt.split(",")
            c["variant"] += 1
            c["multiallelic"] += len(alts) > 1
            spanning = "*" in alts
            indel = any(a != "*" and (a.startswith("<") or len(a) != len(ref)) for a in alts)
            c["spanning_alleles"] += spanning
            c["indels"] += indel
            c["dropped"] += spanning or indel
    finally:
        proc.stdout.close()
        rc = proc.wait()
    if rc != 0:
        raise RuntimeError(f"bcftools query failed on {vcf}")
    return c


def _verify_checksums(manifest: Path, files: list[Path], errors: list) -> None:
    if not manifest.is_file():
        errors.append(f"input.vcf.checksums: manifest not found: {manifest}")
        return
    entries = {}
    for line in manifest.read_text().splitlines():
        if line.strip():
            parts = line.split(None, 1)
            if len(parts) != 2:
                errors.append(f"checksum manifest {manifest}: malformed line {line!r} "
                              "(expected '<hash>  <file name>')")
                return
            entries[Path(parts[1].strip().lstrip("*")).name] = parts[0].lower()
    for f in files:
        want = entries.get(f.name)
        if want is None:
            errors.append(f"checksum manifest has no entry for {f.name}")
            continue
        h = hashlib.sha256() if len(want) == 64 else hashlib.md5()
        with open(f, "rb") as fh:
            for block in iter(lambda: fh.read(1 << 22), b""):
                h.update(block)
        if h.hexdigest() != want:
            errors.append(f"checksum mismatch for {f.name}: the file differs from the manifest "
                          "(corrupted or incomplete transfer?)")


def check_phased(cfg: dict, fai: dict[str, int], groups: dict[str, list[str]], scan: int,
                 errors: list[str], warnings: list[str]) -> dict:
    """The phased VCF (input.phased_vcf): files and indexes, contigs against the
    reference index, each chromosome in at most one file, the same samples in
    every file, diploid phased genotypes on the bounded scan (checked whatever the
    raw VCF's problems). Returns its report section; chromosomes and group samples
    it lacks are warnings."""
    files = [Path(f) for f in cfg["input"]["phased_vcf"]["files"]]
    section = {"files": [str(f) for f in files]}
    unreadable = [f"phased VCF not found: {f}" if not f.is_file() else
                  f"no index for the phased VCF {f} (expected {f.name}.tbi or {f.name}.csi)"
                  for f in files if not f.is_file() or not _has_index(f)]
    if unreadable:
        errors.extend(unreadable)
        return section
    chroms = list(cfg["genome"]["chromosomes"])
    holders: dict[str, list[Path]] = {c: [] for c in chroms}
    for f in files:
        header, counts = _header_contigs(f), index_counts(f)
        for chrom in chroms:
            if counts.get(chrom, 0) > 0:
                holders[chrom].append(f)
            if header.get(chrom) is not None and chrom in fai and header[chrom] != fai[chrom]:
                errors.append(f"contig {chrom}: length {header[chrom]} in the phased VCF {f.name} but "
                              f"{fai[chrom]} in the reference index")
    for chrom, held in holders.items():
        if len(held) > 1:
            errors.append(f"contig {chrom} is in more than one phased VCF file: " + ", ".join(f.name for f in held))
    per_file = [_run(["bcftools", "query", "-l", str(f)]).split() for f in files]
    for f, s in zip(files[1:], per_file[1:]):
        if set(s) != set(per_file[0]):
            errors.append(f"the phased VCF {f.name} does not hold the same samples as {files[0].name}")
    try:
        codes = set(apply_rename(per_file[0], read_rename(cfg)).values())
    except ConfigError as exc:
        errors.append(f"phased VCF: {exc}")
        codes = set(per_file[0])
    missing = missing_group_samples(groups, codes)
    if missing:
        warnings.append(missing_samples_message(missing))
    present = [c for c in chroms if holders[c]]
    absent = [c for c in chroms if not holders[c]]
    if absent:
        warnings.append(missing_chromosomes_message(absent))
    seen: dict = {}
    for chrom in present:
        _scan_genotypes(holders[chrom][0], chrom, scan, seen)
    if seen.get("ploidy"):
        errors.append(f"ploidy: only diploid genotypes are supported; found in the phased VCF {seen['ploidy']}")
    if seen.get("unphased"):
        errors.append("phasing: unphased genotypes ('/') were found in the phased VCF (input.phased_vcf)")
    return {**section, "chromosomes": present, "missing_chromosomes": absent, "samples_missing": missing}


def check(cfg: dict) -> tuple[dict, list[str], list[tuple[str, str, str]]]:
    """Return (report, errors, sample rows [(vcf_name, code, group)])."""
    errors: list[str] = []
    warnings: list[str] = []
    vcf_cfg = cfg["input"]["vcf"]
    files = [Path(f) for f in vcf_cfg["files"]]
    chroms = list(cfg["genome"]["chromosomes"])
    scan = cfg["input"].get("check", {}).get("scan_records", 20000)

    for f in files:
        if not f.is_file():
            errors.append(f"VCF not found: {f}")
        elif not _has_index(f):
            errors.append(f"no index for {f} (expected {f.name}.tbi or {f.name}.csi)")
    if errors:
        return {"status": "failed"}, errors, []
    if vcf_cfg.get("checksums"):
        _verify_checksums(Path(vcf_cfg["checksums"]), files, errors)

    # contigs against the reference index
    fai = read_fai(Path(cfg["input"]["reference"]))
    present: dict[str, Path] = {}
    for f in files:
        header = _header_contigs(f)
        counts = index_counts(f)
        for chrom in chroms:
            if chrom in counts and counts[chrom] > 0 or (chrom in header and chrom not in present):
                present.setdefault(chrom, f)
            if chrom in header and header[chrom] is not None and chrom in fai and header[chrom] != fai[chrom]:
                errors.append(f"contig {chrom}: length {header[chrom]} in {f.name} but {fai[chrom]} "
                              "in the reference index")
    for chrom in chroms:
        if chrom not in fai:
            errors.append(f"contig {chrom} is declared in genome.chromosomes but absent from the reference index")
        if chrom not in present:
            errors.append(f"contig {chrom} is declared in genome.chromosomes but absent from the VCF")

    # samples
    per_file = [_run(["bcftools", "query", "-l", str(f)]).split() for f in files]
    vcf_samples = per_file[0]
    for f, s in zip(files[1:], per_file[1:]):
        if set(s) != set(vcf_samples):
            errors.append(f"{f.name} does not hold the same samples as {files[0].name}")
    try:
        rename = apply_rename(vcf_samples, read_rename(cfg))
    except ConfigError as exc:
        errors.append(str(exc))
        rename = {s: s for s in vcf_samples}
    md = cfg["input"]["metadata"]
    rows = read_table(md["table"])
    excluded = read_exclusions(md.get("exclude"))
    groups = derive_groups(rows, md["grouping_column"], excluded)
    wanted = {c for members in groups.values() for c in members}
    by_code = {code: vname for vname, code in rename.items()}
    missing = sorted(wanted - set(by_code))
    if missing:
        errors.append(f"{len(missing)} sample(s) of the metadata table are not in the VCF: "
                      + ", ".join(missing[:20]) + (" ..." if len(missing) > 20 else ""))
    meta_codes = {r["code"] for r in rows}
    unmatched = sorted(c for c in by_code if c not in meta_codes)
    if unmatched:
        warnings.append(f"{len(unmatched)} VCF sample(s) not in the metadata table and ignored: "
                        + ", ".join(unmatched[:20]))
    unmatched_vcf = sorted(by_code[c] for c in unmatched)

    # genotypes: ploidy and phasing on a bounded scan
    seen: dict = {}
    if not errors:
        for chrom, f in present.items():
            _scan_genotypes(f, chrom, scan, seen)
    declared = bool(vcf_cfg.get("phased", False))
    observed = "phased" if seen.get("phased") and not seen.get("unphased") else \
               "unphased" if seen.get("unphased") and not seen.get("phased") else \
               "mixed" if seen else "unknown"
    if seen.get("ploidy"):
        errors.append(f"ploidy: only diploid genotypes are supported; found {seen['ploidy']}")
    if declared and seen.get("unphased"):
        errors.append("phasing: input.vcf.phased is true but unphased genotypes ('/') were found")
    if not declared and observed == "phased" and not (cfg["input"].get("phased_vcf") or {}).get("files"):
        warnings.append("the VCF looks phased but input.vcf.phased is false and no input.phased_vcf is given; "
                        "haplotype-based analyses will be skipped")

    phased_section = None
    if (cfg["input"].get("phased_vcf") or {}).get("files"):
        phased_section = check_phased(cfg, fai, groups, scan, errors, warnings)

    sites = {"total": 0, "variant": 0, "multiallelic": 0, "spanning_alleles": 0, "indels": 0, "dropped": 0}
    if not errors:
        for f in files:
            counts = index_counts(f)
            sites["total"] += sum(counts.get(c, 0) for c in chroms)
            for k, v in _site_counts(f, [c for c in chroms if counts.get(c, 0)] or chroms).items():
                sites[k] += v

    min_size = cfg.get("min_group_size", 8)
    for a in cfg["analyses"]:
        warnings.extend(policy_messages(a, groups, min_size))
    report = {
        "status": "passed" if not errors else "failed",
        "vcf_files": [str(f) for f in files],
        "samples": {"in_vcf": len(vcf_samples), "matched": len(wanted & set(by_code)),
                    "excluded": len(excluded & set(by_code)), "unmatched_in_vcf": unmatched_vcf},
        "groups": {g: len(m) for g, m in groups.items()},
        "contrasts": contrasts(groups),
        "min_group_size": min_size,
        "small_groups": [g for g, m in groups.items() if len(m) < min_size],
        "sites": sites,
        "phasing": {"declared": declared, "observed": observed},
        **({"phased_vcf": phased_section} if phased_section is not None else {}),
        "warnings": warnings,
        "errors": errors,
    }
    samples = [(by_code[c], c, g) for g, m in groups.items() for c in m if c in by_code]
    return report, errors, samples


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--config-json", required=True)
    ap.add_argument("--report", required=True, type=Path)
    ap.add_argument("--samples", required=True, type=Path)
    a = ap.parse_args(argv)
    cfg = json.loads(a.config_json)
    a.report.parent.mkdir(parents=True, exist_ok=True)
    try:
        report, errors, samples = check(cfg)
    except (ConfigError, RuntimeError) as exc:
        report, errors, samples = {"status": "failed"}, [str(exc)], []
    for w in report.get("warnings", []):
        print(f"WARNING: {w}", file=sys.stderr)
    if errors:
        report["errors"] = errors
        failed = a.report.with_name("report.failed.json")
        failed.write_text(json.dumps(report, indent=2))
        print("Input check FAILED:", file=sys.stderr)
        for e in errors:
            print(f"  - {e}", file=sys.stderr)
        print(f"(details: {failed})", file=sys.stderr)
        return 1
    a.report.write_text(json.dumps(report, indent=2))
    a.samples.write_text("vcf_name\tcode\tgroup\n" + "".join("\t".join(r) + "\n" for r in samples))
    print(f"Input check passed: {report['sites']['total']} sites, "
          f"{report['samples']['matched']} samples, {len(report['groups'])} groups")
    return 0


if __name__ == "__main__":
    sys.exit(main())
