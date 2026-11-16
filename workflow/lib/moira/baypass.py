"""BayPass (core model) with one covariance matrix Omega shared by every
chromosome, and contrast statistics C2 for every contrast.

Input: the `baypass` filter-profile stage (biallelic PASS SNPs, global callable
mask), restricted to the region set if given; every group reaching the
minimum size, in alphabetical order. Sites kept: pooled minor allele
frequency of at least `min_maf` and at least one called allele in every group.

Omega is estimated once on a thinned genome-wide SNP set (at most one SNP every
`omega_thin_bp` bases on each chromosome, its first SNP kept, then the next
one far enough), taken in `omega_region_set` if named, otherwise on the
analysed chromosomes minus the declared inversions (an inversion would
dominate the matrix; divergence shared-baypass-covariance); the scan's own
region set does not restrict it. The SNPs used are listed in omega.pos (in the
Omega work directory) so the set can be checked. Groups are always taken in
alphabetical order (count columns, contrast matrix, Omega table). Each chromosome is then cut into slices of
`snps_per_job` consecutive SNPs, each slice one BayPass run with Omega fixed
(-omegafile) and the contrast matrix (one row per contrast A_vs_B, A before B:
+1 for A, -1 for B). Every run has its own seed derived from the global seed;
MCMC parameters are in params.baypass.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

from . import params
from .genotypes import group_columns, gt_blocks, open_samples
from .groups import contrast_groups, symmetric_contrasts
from .mask import read_samples
from .seeds import derive_seed, global_seed
from .tables import read_tsv, write_tsv

MCMC = ("nval", "thin", "burnin", "npilot", "pilotlength")
DEFAULTS = {"profile": "baypass", "min_maf": 0.01, "omega_thin_bp": 1000, "omega_region_set": None,
            "snps_per_job": 50_000, "threads": 8, "nval": 1000, "thin": 20, "burnin": 5000, "npilot": 20,
            "pilotlength": 500}
ANALYSIS = params.Analysis("baypass", DEFAULTS)

XTX_COLUMNS = ["chrom", "pos", "M_P", "SD_P", "M_XtX", "SD_XtX", "XtXst", "log10_pval"]
C2_COLUMNS = ["contrast", "chrom", "pos", "C2", "log10_pval"]


def validate(cfg: dict) -> None:
    s = ANALYSIS.settings(cfg)
    found = ANALYSIS.problems(cfg, positive=("omega_thin_bp", "snps_per_job", "threads", *MCMC),
                              fractions={"min_maf": (0, 0.5, True)})
    rs = s["omega_region_set"]
    if rs is not None and rs not in (cfg.get("regions") or {}):
        found.append(f"params.baypass.omega_region_set: unknown region set '{rs}' "
                     f"(defined: {', '.join(cfg.get('regions') or {}) or 'none'})")
    params.raise_if(found)


# ---- building blocks ----------------------------------------------------------------------------
def contrast_matrix(groups: list[str]) -> tuple[list[str], list[list[int]]]:
    """Contrasts A_vs_B (A before B) and their rows: +1 for A, -1 for B."""
    names = sorted(groups)
    contrasts = symmetric_contrasts([f"{a}_vs_{b}" for a in names for b in names if a != b], names)
    rows = []
    for c in contrasts:
        a, b = contrast_groups(c)
        rows.append([1 if g == a else -1 if g == b else 0 for g in names])
    return contrasts, rows


def spaced_sites(pos: np.ndarray, min_bp: int) -> np.ndarray:
    """The first SNP, then each next SNP at least `min_bp` bases after the last kept."""
    keep = np.zeros(len(pos), dtype=bool)
    last = None
    for i, p in enumerate(pos):
        if last is None or p - last >= min_bp:
            keep[i] = True
            last = p
    return keep


def outside_inversions(pos: np.ndarray, chrom: str, inversions: list[dict] | None) -> np.ndarray:
    keep = np.ones(len(pos), dtype=bool)
    for inv in inversions or []:
        if inv["chrom"] == chrom:
            keep &= ~((pos >= inv["start"]) & (pos <= inv["end"]))
    return keep


def slice_bounds(n_sites: int, size: int) -> list[tuple[int, int]]:
    """[start, stop) of consecutive slices of `size` sites covering all of them."""
    return [(lo, min(lo + size, n_sites)) for lo in range(0, n_sites, size)]


def count_lines(ac: np.ndarray) -> list[str]:
    """BayPass allele count lines: reference and alternate counts of each group."""
    return [" ".join(str(int(v)) for v in site.ravel()) for site in ac]


def keep_sites(ac: np.ndarray, min_maf: float) -> np.ndarray:
    """Sites with a pooled minor allele frequency of at least `min_maf` and at
    least one called allele in every group (ac: sites x groups x (ref, alt))."""
    pooled = ac.sum(axis=1)
    n = pooled.sum(axis=1)
    called = (ac.sum(axis=2) > 0).all(axis=1)
    maf = np.minimum(pooled[:, 0], pooled[:, 1]) / np.maximum(n, 1)
    return called & (maf >= min_maf - 1e-12)


# ---- reading ------------------------------------------------------------------------------------
def allele_counts(cfg: dict, zarr: Path, chrom: str, samples_tsv: Path, groups: list[str],
                  regions: list[dict] | None) -> tuple[np.ndarray, np.ndarray]:
    """(positions, allele counts sites x groups x (ref, alt)) of the kept sites
    inside `regions` (all sites when None)."""
    s = ANALYSIS.settings(cfg)
    group_of = {c: g for _v, c, g in read_samples(samples_tsv)}
    idx = group_columns(open_samples(zarr), group_of, groups, zarr, "baypass")
    pos, acs = [], []
    for p, gt in gt_blocks(zarr, chrom, regions):
        ac = np.stack([np.stack([(gt[:, ix] == 0).sum(axis=(1, 2)), (gt[:, ix] == 1).sum(axis=(1, 2))], axis=1)
                       for ix in idx], axis=1)
        k = keep_sites(ac, s["min_maf"])
        pos.append(p[k])
        acs.append(ac[k])
    if not pos:
        return np.zeros(0, dtype="i8"), np.zeros((0, len(groups), 2), dtype="i8")
    return np.concatenate(pos), np.concatenate(acs)


def _write_lines(path: Path, lines) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f"{line}\n" for line in lines))


# ---- BayPass runs -------------------------------------------------------------------------------
def _run(cfg: dict, binary: str, workdir: Path, prefix: str, seed: int, threads: int, *extra: str) -> None:
    s = ANALYSIS.settings(cfg)
    cmd = [binary, *extra, "-outprefix", prefix, "-nthreads", str(threads), "-seed", str(seed),
           *(a for k in MCMC for a in (f"-{k}", str(s[k])))]
    proc = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True, check=False)
    (workdir / f"{prefix}.log").write_text(" ".join(cmd) + "\n" + proc.stdout + proc.stderr)
    if proc.returncode != 0 or "ERROR" in proc.stdout:
        raise SystemExit(f"baypass: run {prefix} failed (see {workdir / (prefix + '.log')}): "
                         f"{(proc.stdout + proc.stderr)[-1000:]}")


def omega(cfg: dict, binary: str, zarrs: list[Path], chroms: list[str], samples_tsv: Path, groups: list[str],
          workdir: Path, out_matrix: Path, out_table: Path, threads: int) -> None:
    """Omega estimated once on the thinned SNP set of the region set (or outside
    the declared inversions)."""
    s = ANALYSIS.settings(cfg)
    rs = s["omega_region_set"]
    regions = cfg["regions"][rs] if rs else None
    picked, sites = [], []
    for zarr, chrom in zip(zarrs, chroms):
        pos, ac = allele_counts(cfg, zarr, chrom, samples_tsv, groups, regions)
        if not rs:
            where = outside_inversions(pos, chrom, cfg.get("inversions"))
            pos, ac = pos[where], ac[where]
        k = spaced_sites(pos, s["omega_thin_bp"])
        picked.append(ac[k])
        sites += [(chrom, int(p)) for p in pos[k]]
    ac = np.concatenate(picked) if picked else np.zeros((0, len(groups), 2))
    if len(ac) < 100:
        print(f"WARNING: baypass: Omega estimated on {len(ac)} SNPs only (lower params.baypass.omega_thin_bp "
              f"or widen the region set)", file=sys.stderr)
    if not len(ac):
        raise SystemExit("baypass: no SNP to estimate Omega")
    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)
    _write_lines(workdir / "omega.geno", count_lines(ac))
    _write_lines(workdir / "omega.pos", (f"{c}\t{p}" for c, p in sites))
    _run(cfg, binary, workdir, "omega", derive_seed(global_seed(cfg), "baypass", "omega"), threads,
         "-countdatafile", "omega.geno")
    out_matrix.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy(workdir / "omega_mat_omega.out", out_matrix)
    matrix = np.loadtxt(out_matrix, ndmin=2)
    write_tsv(out_table, ["group", *groups], [{"group": g, **dict(zip(groups, row))} for g, row in zip(groups, matrix)])
    print(f"baypass: Omega estimated on {len(ac)} SNPs", file=sys.stderr)


def split(cfg: dict, zarr: Path, chrom: str, samples_tsv: Path, groups: list[str], outdir: Path) -> None:
    """Slices of the chromosome's kept SNPs: s{k}.geno (counts) and s{k}.pos."""
    s = ANALYSIS.settings(cfg)
    pos, ac = allele_counts(cfg, zarr, chrom, samples_tsv, groups, ANALYSIS.regions(cfg))
    outdir.mkdir(parents=True, exist_ok=True)
    for k, (lo, hi) in enumerate(slice_bounds(len(pos), s["snps_per_job"]), start=1):
        _write_lines(outdir / f"s{k}.geno", count_lines(ac[lo:hi]))
        _write_lines(outdir / f"s{k}.pos", pos[lo:hi])
    print(f"baypass: {chrom}: {len(pos)} SNPs in {len(slice_bounds(len(pos), s['snps_per_job']))} slices",
          file=sys.stderr)


def run_slice(cfg: dict, binary: str, geno: Path, omega_matrix: Path, contrast_file: Path, chrom: str, k: int,
              workdir: Path, threads: int) -> None:
    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)
    _run(cfg, binary, workdir, "slice", derive_seed(global_seed(cfg), "baypass", chrom, k), threads,
         "-countdatafile", str(Path(geno).resolve()), "-omegafile", str(Path(omega_matrix).resolve()),
         "-contrastfile", str(Path(contrast_file).resolve()))


def _read_output(path: Path) -> list[dict]:
    """A BayPass summary file (whitespace-separated, header first)."""
    lines = Path(path).read_text().split("\n")
    header = lines[0].split()
    return [dict(zip(header, line.split())) for line in lines[1:] if line.strip()]


def write_contrasts(groups: list[str], out: Path) -> None:
    _contrasts, rows = contrast_matrix(groups)
    _write_lines(out, (" ".join(str(v) for v in row) for row in rows))


def gather_chromosome(groups: list[str], chrom: str, slices: list[tuple[Path, Path]], out_xtx: Path,
                      out_c2: Path) -> None:
    """XtX and C2 rows of the chromosome from its slices (positions file, run directory)."""
    contrasts, _rows = contrast_matrix(groups)
    xtx, c2 = [], []
    for pos_file, rundir in slices:
        pos = [int(x) for x in Path(pos_file).read_text().split()]
        for p, r in zip(pos, _read_output(rundir / "slice_summary_pi_xtx.out")):
            xtx.append({"chrom": chrom, "pos": p, "M_P": r["M_P"], "SD_P": r["SD_P"], "M_XtX": r["M_XtX"],
                        "SD_XtX": r["SD_XtX"], "XtXst": r["XtXst"], "log10_pval": r["log10(1/pval)"]})
        for r in _read_output(rundir / "slice_summary_contrast.out"):
            c2.append({"contrast": contrasts[int(r["CONTRAST"]) - 1], "chrom": chrom, "pos": pos[int(r["MRK"]) - 1],
                       "C2": r["C2"], "log10_pval": r["log10(1/pval)"]})
    write_tsv(out_xtx, XTX_COLUMNS, xtx)
    write_tsv(out_c2, C2_COLUMNS, sorted(c2, key=lambda r: (contrasts.index(r["contrast"]), r["pos"])))


def gather(groups: list[str], xtx_parts: list[Path], c2_parts: list[Path], outdir: Path) -> None:
    rows = [r for p in xtx_parts for r in read_tsv(p)]
    write_tsv(outdir / "xtx.tsv", XTX_COLUMNS, rows)
    contrasts, _rows = contrast_matrix(groups)
    c2 = [r for p in c2_parts for r in read_tsv(p)]
    for c in contrasts:
        write_tsv(outdir / f"{c}.c2.tsv", C2_COLUMNS, [r for r in c2 if r["contrast"] == c])


# ---- CLI ----------------------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    omega_p = sub.add_parser("omega")
    split_p = sub.add_parser("split")
    run_p = sub.add_parser("run")
    for p in (omega_p, split_p, run_p):
        p.add_argument("--config-json", required=True)
        p.add_argument("--groups", nargs="+", required=True)
    for p in (omega_p, run_p):
        p.add_argument("--binary", required=True)
        p.add_argument("--threads", required=True, type=int)
        p.add_argument("--workdir", required=True, type=Path)
    omega_p.add_argument("--zarrs", nargs="+", required=True, type=Path)
    omega_p.add_argument("--chroms", nargs="+", required=True)
    omega_p.add_argument("--samples", required=True, type=Path)
    omega_p.add_argument("--matrix", required=True, type=Path)
    omega_p.add_argument("--table", required=True, type=Path)
    omega_p.add_argument("--contrasts", required=True, type=Path)
    split_p.add_argument("--zarr", required=True, type=Path)
    split_p.add_argument("--chrom", required=True)
    split_p.add_argument("--samples", required=True, type=Path)
    split_p.add_argument("--outdir", required=True, type=Path)
    run_p.add_argument("--geno", required=True, type=Path)
    run_p.add_argument("--omega", required=True, type=Path)
    run_p.add_argument("--contrasts", required=True, type=Path)
    run_p.add_argument("--chrom", required=True)
    run_p.add_argument("--slice", required=True, type=int)
    chrom_p = sub.add_parser("gather-chrom")
    chrom_p.add_argument("--groups", nargs="+", required=True)
    chrom_p.add_argument("--chrom", required=True)
    chrom_p.add_argument("--positions", nargs="+", required=True, type=Path)
    chrom_p.add_argument("--runs", nargs="+", required=True, type=Path)  # each run's XtX summary
    chrom_p.add_argument("--xtx", required=True, type=Path)
    chrom_p.add_argument("--c2", required=True, type=Path)
    gather_p = sub.add_parser("gather")
    gather_p.add_argument("--groups", nargs="+", required=True)
    gather_p.add_argument("--xtx", nargs="+", required=True, type=Path)
    gather_p.add_argument("--c2", nargs="+", required=True, type=Path)
    gather_p.add_argument("--outdir", required=True, type=Path)
    plot_p = sub.add_parser("plot")
    plot_p.add_argument("--config-json", required=True)
    plot_p.add_argument("--groups", nargs="+", required=True)
    plot_p.add_argument("--outdir", required=True, type=Path)
    plot_p.add_argument("--colors", required=True, type=Path)
    plot_p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    a.groups = sorted(a.groups)  # one order everywhere: count columns, contrasts, Omega table
    if a.cmd == "gather-chrom":
        gather_chromosome(a.groups, a.chrom, [(pos, run.parent) for pos, run in zip(a.positions, a.runs)],
                          a.xtx, a.c2)
        return 0
    if a.cmd == "gather":
        gather(a.groups, a.xtx, a.c2, a.outdir)
        return 0
    cfg = json.loads(a.config_json)
    if a.cmd == "omega":
        write_contrasts(a.groups, a.contrasts)
        omega(cfg, a.binary, a.zarrs, a.chroms, a.samples, a.groups, a.workdir, a.matrix, a.table, a.threads)
    elif a.cmd == "split":
        split(cfg, a.zarr, a.chrom, a.samples, a.groups, a.outdir)
    elif a.cmd == "run":
        run_slice(cfg, a.binary, a.geno, a.omega, a.contrasts, a.chrom, a.slice, a.workdir, a.threads)
    else:
        from .plots.baypass import plot
        plot(cfg, a.groups, a.outdir, a.colors, a.figdir)
    return 0
