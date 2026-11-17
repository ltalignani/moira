"""H12 (Garud et al. 2015) per group in fixed windows of SNPs, from phased data.

Input: the group biallelic stage (on the group callable mask unless
params.h12.use_mask is false), restricted to the region set if given. Sites
kept: no missing haplotype in the group and a minor allele frequency of at
least `min_maf` within the group (calls that are not phased diploid count as
missing). Each chromosome is cut into consecutive, non-overlapping windows of
`window_snps` kept sites; the incomplete last window is dropped, so a
chromosome with fewer kept sites gives no window (divergence h12-site-filter).
Per window: H1, H12, H123 and H2/H1 (column h1_2, the reference method's name)
from scikit-allel2's garud_h; start and end are the positions of the window's
first and last SNP.
The analysis needs phased haplotypes (moira.haplotypes: the phased VCF's group
stage, else the raw VCF's when declared phased); groups under the minimum
group size are skipped.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

from . import params
from .genotypes import in_regions
from .haplotypes import reconciliation_line
from .tables import concat_tsv, write_tsv

DEFAULTS = {"window_snps": 1000, "min_maf": 0.01}
ANALYSIS = params.Analysis("h12", DEFAULTS)

COLUMNS = ["group", "chrom", "start", "end", "snp_count", "h1", "h12", "h123", "h1_2"]
READ_LINES = 20_000  # sites parsed at once
MAF_TOLERANCE = 1e-12  # a frequency equal to min_maf is kept despite floating-point rounding


def validate(cfg: dict) -> None:
    params.raise_if(ANALYSIS.problems(cfg, positive=("window_snps",), fractions={"min_maf": (0, 0.5, True)}))


def window_bounds(n_sites: int, size: int) -> list[tuple[int, int]]:
    """[start, stop) indices of the complete windows of `size` sites."""
    return [(lo, lo + size) for lo in range(0, n_sites - size + 1, size)]


def keep_sites(haplotypes: np.ndarray, min_maf: float) -> np.ndarray:
    """Sites (rows) with no missing haplotype (-1) and a minor allele frequency
    of at least `min_maf`."""
    complete = (haplotypes >= 0).all(axis=1)
    n = haplotypes.shape[1]
    alt = (haplotypes == 1).sum(axis=1)
    maf = np.minimum(alt, n - alt) / n
    return complete & (maf >= min_maf - MAF_TOLERANCE)


def _haplotype_pair(gt: str) -> tuple[int, int] | None:
    """The two alleles of a phased diploid call ("0|1", missing allele -1);
    None for any other call (unphased, haploid, missing)."""
    if len(gt) == 3 and gt[1] == "|":
        return (-1 if gt[0] == "." else int(gt[0])), (-1 if gt[2] == "." else int(gt[2]))
    return None


def _chunk(pos: list[int], rows: list[int], chrom: str, regions: list[dict] | None):
    p = np.asarray(pos, dtype="i8")
    h = np.asarray(rows, dtype="i1").reshape(len(pos), -1)
    keep = in_regions(p, chrom, regions)
    return p[keep], h[keep]


def read_haplotypes(bcf: Path, chrom: str, regions: list[dict] | None, counts: dict):
    """(positions, haplotypes sites x 2n, -1 missing) of the stage, by chunks of
    READ_LINES sites, from the phased genotypes; counts["other_calls"] gets the
    calls that are not phased diploid (both haplotypes then missing)."""
    with subprocess.Popen(["bcftools", "query", "-f", "%POS[\t%GT]\n", str(bcf)], stdout=subprocess.PIPE,
                          text=True) as proc:
        pos, rows = [], []
        for line in proc.stdout:
            fields = line.rstrip("\n").split("\t")
            pos.append(int(fields[0]))
            for gt in fields[1:]:
                pair = _haplotype_pair(gt)
                if pair is None:
                    counts["other_calls"] += 1
                    pair = (-1, -1)
                rows += pair
            if len(pos) == READ_LINES:
                yield _chunk(pos, rows, chrom, regions)
                pos, rows = [], []
        if pos:
            yield _chunk(pos, rows, chrom, regions)
    if proc.returncode != 0:
        raise SystemExit(f"h12: bcftools query failed on {bcf}")


def scan_chromosome(cfg: dict, group: str, chrom: str, bcf: Path, out: Path,
                    reconciliation: Path | None = None) -> None:
    import allel2

    if reconciliation:
        print(f"h12: {group} {chrom}: {reconciliation_line(reconciliation)}", file=sys.stderr)
    s = ANALYSIS.settings(cfg)
    size = s["window_snps"]
    buf_pos, buf_hap, rows = np.zeros(0, dtype="i8"), None, []
    read = kept = 0
    counts = {"other_calls": 0}
    for pos, hap in read_haplotypes(bcf, chrom, ANALYSIS.regions(cfg), counts):
        read += len(pos)
        k = keep_sites(hap, s["min_maf"])
        kept += int(k.sum())
        buf_pos = np.concatenate([buf_pos, pos[k]])
        buf_hap = hap[k] if buf_hap is None else np.concatenate([buf_hap, hap[k]])
        bounds = window_bounds(len(buf_pos), size)
        for lo, hi in bounds:
            h1, h12, h123, h1_2 = allel2.garud_h(buf_hap[lo:hi])
            rows.append({"group": group, "chrom": chrom, "start": int(buf_pos[lo]), "end": int(buf_pos[hi - 1]),
                         "snp_count": hi - lo, "h1": h1, "h12": h12, "h123": h123, "h1_2": h1_2})
        if bounds:
            used = bounds[-1][1]
            buf_pos, buf_hap = buf_pos[used:], buf_hap[used:]
    print(f"h12: {group} {chrom}: {read} sites read, {kept} kept (complete, MAF >= {s['min_maf']}), "
          f"{counts['other_calls']} calls not phased diploid (counted as missing), "
          f"{len(rows)} windows of {size} SNPs, {len(buf_pos)} sites left in the incomplete last window",
          file=sys.stderr)
    write_tsv(out, COLUMNS, rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("scan")
    c.add_argument("--config-json", required=True)
    c.add_argument("--group", required=True)
    c.add_argument("--chrom", required=True)
    c.add_argument("--bcf", required=True, type=Path)
    c.add_argument("--reconciliation", type=Path)
    c.add_argument("--out", required=True, type=Path)
    g = sub.add_parser("gather")
    g.add_argument("--parts", nargs="+", required=True, type=Path)
    g.add_argument("--out", required=True, type=Path)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--groups", nargs="+", required=True)
    p.add_argument("--tables", nargs="+", required=True, type=Path)
    p.add_argument("--colors", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "scan":
        scan_chromosome(json.loads(a.config_json), a.group, a.chrom, a.bcf, a.out, a.reconciliation)
    elif a.cmd == "gather":
        concat_tsv(a.parts, a.out)
    else:
        from .plots.h12 import plot
        plot(json.loads(a.config_json), dict(zip(a.groups, a.tables)), a.colors, a.figdir)
    return 0
