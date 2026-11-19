"""Haplotype source of the haplotype-based analyses (H12, XP-EHH, any analysis
declaring `needs_haplotypes` in moira.analyses) and the phased VCF.

Source, decided once at workflow start: the phased stage (Moira's phasing, the
optional module `phasing`) or the phased VCF (input.phased_vcf), never both (the
config is refused), else the raw VCF when declared phased (input.vcf.phased),
else none (the analyses are skipped). Phasing runs only for an enabled
haplotype-based analysis. Phased haplotypes are used only at the biallelic PASS SNPs
of the raw VCF with identical REF and ALT (`reconcile`).

The samples and chromosomes of the phased VCF are read at workflow start in pure
Python (the Snakemake environment has no bcftools): samples from the header
(bgzipped VCF or BCF), chromosomes holding records from the index (.tbi or .csi).
"""
from __future__ import annotations

import gzip
import re
import struct
from collections.abc import Iterator
from pathlib import Path

from .analyses import ANALYSES
from .config import ConfigError
from .groups import apply_rename, read_rename
from .tables import read_tsv

RECONCILE_COLUMNS = ["chrom", "kept", "absent_from_raw", "allele_mismatch", "raw_only", "unphased_calls"]


def needs_haplotypes(analysis: str) -> bool:
    return bool(ANALYSES.get(analysis, {}).get("needs_haplotypes"))


def source(cfg: dict) -> str | None:
    """"phased_stage", "phased_vcf", "raw" or None."""
    if "phasing" in cfg["analyses"] and any(needs_haplotypes(a) for a in cfg["analyses"]):
        return "phased_stage"
    if (cfg["input"].get("phased_vcf") or {}).get("files"):
        return "phased_vcf"
    return "raw" if cfg["input"]["vcf"].get("phased") else None


# How the dashboard names each haplotype source (overview row, note on each haplotype-based entry).
SOURCE_LABELS = {"phased_stage": "phased stage (Moira's phasing)", "phased_vcf": "phased VCF",
                 "raw": "raw VCF (declared phased)", None: "none (haplotype-based analyses skipped)"}


def source_note(cfg: dict) -> str:
    """The note at the top of every haplotype-based dashboard entry: the haplotype
    source, and that the raw VCF is not used when declared phased but overridden."""
    src = source(cfg)
    note = f"Haplotypes from: {SOURCE_LABELS[src]}"
    if src in ("phased_stage", "phased_vcf") and cfg["input"]["vcf"].get("phased"):
        note += "; the raw VCF, declared phased, is not used for haplotypes"
    return note


# ---- reconciliation with the raw biallelic stage ------------------------------
def reconcile(phased: Iterator[tuple], raw: Iterator[tuple], counts: dict) -> Iterator[bool]:
    """For each phased record (pos, ref, alt, ...), in position order: True when
    the raw biallelic stage (records (pos, ref, alt) in position order) has a site
    at that position with the same REF and ALT. `counts` gets kept,
    absent_from_raw, allele_mismatch and raw_only (raw sites without any phased
    record at their position)."""
    counts.update(kept=0, absent_from_raw=0, allele_mismatch=0, raw_only=0)
    cur = next(raw, None)
    cur_seen = False  # a phased record fell on the current raw site
    for rec in phased:
        pos, ref, alt = int(rec[0]), rec[1], rec[2]
        while cur is not None and int(cur[0]) < pos:
            counts["raw_only"] += not cur_seen
            cur, cur_seen = next(raw, None), False
        if cur is None or int(cur[0]) != pos:
            counts["absent_from_raw"] += 1
            yield False
            continue
        cur_seen = True
        if (cur[1], cur[2]) == (ref, alt):
            counts["kept"] += 1
            yield True
        else:
            counts["allele_mismatch"] += 1
            yield False
    while cur is not None:
        counts["raw_only"] += not cur_seen
        cur, cur_seen = next(raw, None), False


# ---- header and index, in pure Python -----------------------------------------
def _bcf_text(path: Path) -> str:
    with gzip.open(path, "rb") as fh:
        if fh.read(5) != b"BCF\x02\x02":
            raise ConfigError(f"{path}: not a BCF 2.2 file")
        (n,) = struct.unpack("<I", fh.read(4))
        return fh.read(n).decode().rstrip("\x00")


def header_text(path: Path) -> str:
    """The text header of a bgzipped VCF or a BCF."""
    path = Path(path)
    if path.suffix == ".bcf":
        return _bcf_text(path)
    lines = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            lines.append(line)
            if line.startswith("#CHROM"):
                break
    return "".join(lines)


def vcf_samples(path: Path) -> list[str]:
    for line in header_text(path).splitlines():
        if line.startswith("#CHROM"):
            return line.split("\t")[9:]
    raise ConfigError(f"{path}: no #CHROM header line")


def _index_path(path: Path) -> Path | None:
    for ext in (".csi", ".tbi"):
        p = Path(str(path) + ext)
        if p.is_file():
            return p
    return None


def _tabix_names(buf: bytes, at: int) -> tuple[list[str], int]:
    """Names of a tabix header (format ... skip, l_nm, names) starting at `at`."""
    (l_nm,) = struct.unpack_from("<i", buf, at + 24)
    names = buf[at + 28:at + 28 + l_nm].split(b"\x00")
    return [n.decode() for n in names if n], at + 28 + l_nm


def _bcf_contigs(path: Path) -> list[str]:
    """Contig names of a BCF header in dictionary order (IDX= honoured)."""
    contigs, order = [], {}
    for line in _bcf_text(path).splitlines():
        m = re.match(r"##contig=<ID=([^,>]+)", line)
        if m:
            idx = re.search(r"IDX=(\d+)", line)
            order[m.group(1)] = int(idx.group(1)) if idx else len(contigs)
            contigs.append(m.group(1))
    return sorted(contigs, key=order.get)


def indexed_contigs(path: Path) -> set[str]:
    """Contigs holding at least one record, from the .csi or .tbi index."""
    path = Path(path)
    idx = _index_path(path)
    if idx is None:
        raise ConfigError(f"no index for {path} (expected {path.name}.tbi or {path.name}.csi)")
    with gzip.open(idx, "rb") as fh:
        buf = fh.read()
    magic = buf[:4]
    if magic == b"TBI\x01":
        (n_ref,) = struct.unpack_from("<i", buf, 4)
        names, at = _tabix_names(buf, 8)
        bin_head, chunk = 8, 16  # bin, n_chunk
        tbi = True
    elif magic == b"CSI\x01":
        _min_shift, _depth, l_aux = struct.unpack_from("<iii", buf, 4)
        names = _tabix_names(buf, 16)[0] if l_aux else _bcf_contigs(path)
        at = 16 + l_aux
        (n_ref,) = struct.unpack_from("<i", buf, at)
        at += 4
        bin_head, chunk = 16, 16  # bin, loffset, n_chunk
        tbi = False
    else:
        raise ConfigError(f"{idx}: not a tabix or CSI index")
    present = set()
    for i in range(n_ref):
        (n_bin,) = struct.unpack_from("<i", buf, at)
        at += 4
        if n_bin > 0 and i < len(names):
            present.add(names[i])
        for _ in range(n_bin):
            (n_chunk,) = struct.unpack_from("<i", buf, at + bin_head - 4)
            at += bin_head + n_chunk * chunk
        if tbi:
            (n_intv,) = struct.unpack_from("<i", buf, at)
            at += 4 + 8 * n_intv
    return present


def missing_group_samples(groups: dict[str, list[str]], codes: set[str]) -> list[str]:
    """Samples of the groups (sample codes) the phased VCF does not hold."""
    return [c for m in groups.values() for c in m if c not in codes]


def missing_samples_message(missing: list[str]) -> str:
    return (f"{len(missing)} sample(s) of the groups are not in the phased VCF and are left out of the "
            "haplotype-based analyses: " + ", ".join(missing[:20]) + (" ..." if len(missing) > 20 else ""))


def missing_chromosomes_message(chroms: list[str]) -> str:
    return f"chromosome(s) not in the phased VCF, left out of the haplotype-based analyses: {', '.join(chroms)}"


def reconciliation_line(path: Path) -> str:
    """One log line from a reconciliation table of the phased stage."""
    r = read_tsv(path)[0]
    return (f"phased VCF sites of {r['chrom']}: {r['kept']} kept; left out: {r['absent_from_raw']} absent from the "
            f"raw biallelic stage, {r['allele_mismatch']} allele mismatch; {r['raw_only']} raw sites without a "
            f"phased record; {r['unphased_calls']} unphased calls set missing at the kept sites")


def read_phased(cfg: dict, groups: dict[str, list[str]]) -> dict:
    """What the phased VCF holds, read at workflow start: per group its samples
    present (after the raw VCF's renaming), the samples of the groups missing
    from it and the chromosomes holding records."""
    files = [Path(f) for f in cfg["input"]["phased_vcf"]["files"]]
    for f in files:
        if not f.is_file():
            raise ConfigError(f"phased VCF not found: {f}")
    codes, chroms = set(), set()
    rename = read_rename(cfg)
    for f in files:
        codes |= set(apply_rename(vcf_samples(f), rename).values())
        chroms |= indexed_contigs(f)
    present = {g: [c for c in m if c in codes] for g, m in groups.items()}
    return {"groups": present, "missing_samples": missing_group_samples(groups, codes), "chroms": chroms}
