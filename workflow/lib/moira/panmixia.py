"""Panmixia test between two population groups, with a null built by permuting
group labels across individuals.

For a pair A_vs_B, the folded joint site frequency spectrum (each group
projected hypergeometrically to n_A and n_B chromosomes) is compared with its
panmictic expectation: the pooled copies of each site split at random between
the groups (the pooled spectrum projected to n_A + n_B chromosomes, each class
divided hypergeometrically). The statistic is sum (o - e)^2 / ((o + e) / 2)
over the polymorphic cells. Permuting the group labels of the pair's
individuals (sizes kept) gives the null distribution; p = (1 + permutations at
least as large) / (1 + permutations). A block bootstrap over fixed-size genomic
blocks gives an interval on the observed statistic only.

Input: the `panmixia` filter-profile stage (biallelic PASS SNPs, global callable
mask, no frequency filter). n defaults to the largest size keeping 90% of the
pair's polymorphic sites in each group, fixed per group in
params.panmixia.projection. Each pair is computed once (A before B). The
observed labelling is one job per pair, the permutations jobs of
`permutations_per_job`, each seeded from the global seed.

Allele counts are taken with a matrix product of the called and alternate copies
per individual by the labellings (one column per permutation), not with
scikit-allel2, so that a job's permutations share one pass over the sites; that
pass still projects every site once per permutation, so a job's cost grows with
sites x permutations_per_job.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

from . import params
from .genotypes import group_columns, gt_blocks, open_samples
from .groups import contrast_groups
from .mask import read_samples
from .seeds import derive_seed, global_seed
from .sfs import hypergeometric_rows, projection_size
from .tables import read_tsv, write_tsv

DEFAULTS = {"profile": "panmixia", "projection": None, "permutations": 1000, "permutations_per_job": 100,
            "bootstrap_replicates": 200, "block_size": 500_000}
ANALYSIS = params.Analysis("panmixia", DEFAULTS)

MIN_PROJECTION = 2
MIN_BLOCKS = 10  # fewer bootstrap blocks than this: warning
MIN_EXPECTED_FOR_RESIDUAL = 0.1  # cells expected below this have no residual (dadi's mask)
READ_BLOCK = 50_000  # sites read at once

OBSERVED_COLUMNS = ["contrast", "n_a", "n_b", "sites", "chi2", "chi2_low", "chi2_high", "blocks"]
SUMMARY_COLUMNS = ["contrast", "n_a", "n_b", "sites", "chi2", "chi2_low", "chi2_high", "null_mean", "null_sd",
                   "p_value", "permutations"]
SPECTRUM_COLUMNS = ["i", "j", "observed", "expected", "residual"]
NULL_COLUMNS = ["permutation", "chi2"]


def _is_int(x) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)


def validate(cfg: dict) -> None:
    s = ANALYSIS.settings(cfg)
    found = ANALYSIS.problems(cfg, positive=("permutations", "permutations_per_job", "bootstrap_replicates",
                                             "block_size"))
    p = s["projection"]
    if p is not None and (not isinstance(p, dict)
                          or not all(_is_int(n) and n >= MIN_PROJECTION for n in p.values())):
        found.append(f"params.panmixia.projection: must be null or a map of group to an integer >= "
                     f"{MIN_PROJECTION} (got {p!r})")
    params.raise_if(found)


# ---- spectra ----------------------------------------------------------------------------------
def _spectra(an_a, ac_a, an_b, ac_b, n_a: int, n_b: int) -> tuple[np.ndarray, np.ndarray]:
    """(joint spectrum (n_a+1) x (n_b+1), pooled spectrum projected to n_a+n_b) of
    the sites with at least n_a and n_b called chromosomes in A and B."""
    an_a, ac_a, an_b, ac_b = (np.asarray(v, dtype="i8") for v in (an_a, ac_a, an_b, ac_b))
    keep = (an_a >= n_a) & (an_b >= n_b)
    joint, pooled = np.zeros((n_a + 1, n_b + 1)), np.zeros(n_a + n_b + 1)
    if not keep.any():
        return joint, pooled
    an_a, ac_a, an_b, ac_b = an_a[keep], ac_a[keep], an_b[keep], ac_b[keep]
    w = int(max(an_a.max(), an_b.max())) + 1
    codes, counts = np.unique(((an_a * w + ac_a) * w + an_b) * w + ac_b, return_counts=True)
    rest, u_ac_b = np.divmod(codes, w)
    rest, u_an_b = np.divmod(rest, w)
    u_an_a, u_ac_a = np.divmod(rest, w)
    rows_a = hypergeometric_rows(u_an_a, u_ac_a, n_a)
    rows_b = hypergeometric_rows(u_an_b, u_ac_b, n_b)
    joint = rows_a.T @ (counts[:, None] * rows_b)
    pooled = counts @ hypergeometric_rows(u_an_a + u_an_b, u_ac_a + u_ac_b, n_a + n_b)
    return joint, pooled


def _panmictic_expectation(pooled: np.ndarray, n_a: int, n_b: int) -> np.ndarray:
    """Panmictic joint spectrum: each pooled class k divided between A (i copies)
    and B (k - i) as a random draw of n_a of the n_a + n_b chromosomes."""
    m = n_a + n_b
    rows = hypergeometric_rows(np.full(m + 1, m), np.arange(m + 1), n_a)  # P(i | k)
    out = np.zeros((n_a + 1, n_b + 1))
    for k in range(m + 1):
        i = np.arange(max(0, k - n_b), min(k, n_a) + 1)
        out[i, k - i] += pooled[k] * rows[k, i]
    return out


def joint_spectrum(an_a, ac_a, an_b, ac_b, n_a: int, n_b: int) -> np.ndarray:
    """Unfolded joint spectrum of the pair after projection to n_a and n_b."""
    return _spectra(an_a, ac_a, an_b, ac_b, n_a, n_b)[0]


def expectation(an_a, ac_a, an_b, ac_b, n_a: int, n_b: int) -> np.ndarray:
    """Unfolded joint spectrum expected if the pair were one panmictic group."""
    return _panmictic_expectation(_spectra(an_a, ac_a, an_b, ac_b, n_a, n_b)[1], n_a, n_b)


def fold(joint: np.ndarray) -> np.ndarray:
    """Folded on the minor allele of the pooled sample: a cell holding more than
    half of the n_a + n_b copies moves onto (n_a - i, n_b - j); of two cells
    holding exactly half, the first in (i, j) order keeps both."""
    n_a, n_b = joint.shape[0] - 1, joint.shape[1] - 1
    m = n_a + n_b
    out = np.zeros_like(joint, dtype=float)
    for i in range(n_a + 1):
        for j in range(n_b + 1):
            mirror = (n_a - i, n_b - j)
            if 2 * (i + j) > m or (2 * (i + j) == m and mirror < (i, j)):
                out[mirror] += joint[i, j]
            else:
                out[i, j] += joint[i, j]
    return out


def statistic(observed: np.ndarray, expected: np.ndarray) -> float:
    """sum (o - e)^2 / ((o + e) / 2) over the polymorphic cells (both corners
    excluded) that are not empty in both spectra."""
    o, e = np.asarray(observed, dtype=float).copy(), np.asarray(expected, dtype=float).copy()
    for corner in ((0, 0), (o.shape[0] - 1, o.shape[1] - 1)):
        o[corner] = e[corner] = 0.0
    used = (o + e) > 0
    return float(np.sum((o[used] - e[used]) ** 2 / ((o[used] + e[used]) / 2)))


def p_value(observed: float, null) -> float:
    null = np.asarray(null, dtype=float)
    return float((1 + np.sum(null >= observed)) / (1 + len(null)))


def residuals(observed: np.ndarray, expected: np.ndarray) -> np.ndarray:
    """Anscombe Poisson residuals; NaN where less than 0.1 site is expected."""
    o, e = np.asarray(observed, dtype=float), np.asarray(expected, dtype=float)
    out = np.full(o.shape, np.nan)
    ok = e >= MIN_EXPECTED_FOR_RESIDUAL
    out[ok] = 1.5 * (o[ok] ** (2 / 3) - e[ok] ** (2 / 3)) / e[ok] ** (1 / 6)
    return out


def _chi2(joint: np.ndarray, pooled: np.ndarray) -> float:
    n_a, n_b = joint.shape[0] - 1, joint.shape[1] - 1
    return statistic(fold(joint), fold(_panmictic_expectation(pooled, n_a, n_b)))


# ---- reading the pair -------------------------------------------------------------------------
def _pair_counts(cfg: dict, zarrs: list[Path], chroms: list[str], samples_tsv: Path, groups: tuple[str, str]):
    """Per read block: (chrom, positions, called and alternate copies per site x
    individual, A's individuals first), and the number of A's individuals."""
    regions = ANALYSIS.regions(cfg)
    group_of = {c: g for _v, c, g in read_samples(samples_tsv)}
    for chrom, path in zip(chroms, zarrs):
        names = open_samples(path)
        idx = group_columns(names, group_of, groups, path, "panmixia")
        cols = idx[0] + idx[1]
        for pos, gt in gt_blocks(path, chrom, regions, READ_BLOCK):
            sub = gt[:, cols]
            yield chrom, pos, (sub >= 0).sum(axis=2).astype("f4"), (sub == 1).sum(axis=2).astype("f4"), len(idx[0])


def _labelled(called: np.ndarray, alt: np.ndarray, labels: np.ndarray):
    """(AN, AC) of A and B for each labelling (columns of `labels`, 1 = A)."""
    an_a = np.rint(called @ labels).astype("i8")
    ac_a = np.rint(alt @ labels).astype("i8")
    an_all = called.sum(axis=1).astype("i8")[:, None]
    ac_all = alt.sum(axis=1).astype("i8")[:, None]
    return an_a, ac_a, an_all - an_a, ac_all - ac_a


def _projection(cfg: dict, contrast: str, groups: tuple[str, str], counts: list[tuple]) -> tuple[int, int]:
    """n per group: fixed in params.panmixia.projection, else the largest keeping
    90% of the pair's polymorphic sites."""
    fixed = ANALYSIS.settings(cfg)["projection"] or {}
    an_a = np.concatenate([c[2] for c in counts])
    ac_a = np.concatenate([c[3] for c in counts])
    an_b = np.concatenate([c[4] for c in counts])
    ac_b = np.concatenate([c[5] for c in counts])
    poly = (ac_a + ac_b > 0) & (ac_a + ac_b < an_a + an_b)
    if not poly.any():
        raise SystemExit(f"panmixia: {contrast}: no polymorphic site")
    return tuple(projection_size(an[poly], fixed.get(g), f"panmixia: {contrast}: {g}", MIN_PROJECTION,
                                 "set params.panmixia.projection")
                 for g, an in zip(groups, (an_a, an_b)))


# ---- observed labelling and bootstrap ---------------------------------------------------------
def _observed_counts(cfg: dict, zarrs: list[Path], chroms: list[str], samples_tsv: Path, groups: tuple[str, str],
                     block_size: int) -> list[tuple]:
    """(chrom, bootstrap block, AN and AC of A, AN and AC of B) per read block, under
    the observed labels: one pass over the sites serves the projection and the spectra."""
    out = []
    for chrom, pos, called, alt, n_ind_a in _pair_counts(cfg, zarrs, chroms, samples_tsv, groups):
        labels = np.zeros((called.shape[1], 1), dtype="f4")
        labels[:n_ind_a] = 1
        an_a, ac_a, an_b, ac_b = (v[:, 0].astype("i4") for v in _labelled(called, alt, labels))
        out.append((chrom, pos // block_size, an_a, ac_a, an_b, ac_b))
    return out


def observed(cfg: dict, zarrs: list[Path], chroms: list[str], samples_tsv: Path, contrast: str,
             out_row: Path, out_spectrum: Path) -> None:
    s = ANALYSIS.settings(cfg)
    groups = contrast_groups(contrast)
    counts = _observed_counts(cfg, zarrs, chroms, samples_tsv, groups, s["block_size"])
    if not counts:
        raise SystemExit(f"panmixia: {contrast}: no site")
    n_a, n_b = _projection(cfg, contrast, groups, counts)
    by_block: dict[tuple[str, int], list[np.ndarray]] = {}
    for chrom, block_of, an_a, ac_a, an_b, ac_b in counts:
        for b in np.unique(block_of):
            k = block_of == b
            joint, pooled = _spectra(an_a[k], ac_a[k], an_b[k], ac_b[k], n_a, n_b)
            acc = by_block.setdefault((chrom, int(b)), [np.zeros_like(joint), np.zeros_like(pooled)])
            acc[0] += joint
            acc[1] += pooled
    joints = np.array([v[0] for v in by_block.values()])
    pooleds = np.array([v[1] for v in by_block.values()])
    joint, pooled = joints.sum(axis=0), pooleds.sum(axis=0)
    if joint.sum() == 0:
        raise SystemExit(f"panmixia: {contrast}: no site has {n_a} and {n_b} called chromosomes")
    chi2 = _chi2(joint, pooled)
    if len(by_block) < MIN_BLOCKS:
        print(f"WARNING: panmixia: {contrast}: {len(by_block)} bootstrap blocks of {s['block_size']} bp, fewer "
              f"than {MIN_BLOCKS}: the interval on the statistic is unreliable (lower params.panmixia.block_size)",
              file=sys.stderr)
    rng = np.random.default_rng(derive_seed(global_seed(cfg), "panmixia", contrast, "bootstrap"))
    boot = []
    for _ in range(s["bootstrap_replicates"]):
        w = np.bincount(rng.integers(0, len(by_block), len(by_block)), minlength=len(by_block)).astype(float)
        boot.append(_chi2(np.tensordot(w, joints, axes=1), w @ pooleds))
    low, high = np.percentile(boot, [2.5, 97.5])
    write_tsv(out_row, OBSERVED_COLUMNS, [{"contrast": contrast, "n_a": n_a, "n_b": n_b, "sites": float(joint.sum()),
                                           "chi2": chi2, "chi2_low": float(low), "chi2_high": float(high),
                                           "blocks": len(by_block)}])
    obs, exp = fold(joint), fold(_panmictic_expectation(pooled, n_a, n_b))
    res = residuals(obs, exp)
    unused_cells = fold(np.ones_like(joint)) == 0  # emptied by folding
    write_tsv(out_spectrum, SPECTRUM_COLUMNS, [
        {"i": i, "j": j, "observed": obs[i, j], "expected": exp[i, j], "residual": res[i, j]}
        for i in range(n_a + 1) for j in range(n_b + 1)
        if not unused_cells[i, j] and (i, j) not in ((0, 0), (n_a, n_b))])


# ---- permutations -----------------------------------------------------------------------------
def n_chunks(cfg: dict) -> int:
    s = ANALYSIS.settings(cfg)
    return math.ceil(s["permutations"] / s["permutations_per_job"])


def permute(cfg: dict, zarrs: list[Path], chroms: list[str], samples_tsv: Path, contrast: str, chunk: int,
            observed_row: Path, out: Path) -> None:
    """The statistic for one job's share of the permutations of group labels."""
    s = ANALYSIS.settings(cfg)
    groups = contrast_groups(contrast)
    row = read_tsv(observed_row)[0]
    n_a, n_b = int(row["n_a"]), int(row["n_b"])
    first = (chunk - 1) * s["permutations_per_job"]
    count = min(s["permutations_per_job"], s["permutations"] - first)
    rng = np.random.default_rng(derive_seed(global_seed(cfg), "panmixia", contrast, "permutations", chunk))
    labels = None
    joints = np.zeros((count, n_a + 1, n_b + 1))
    pooleds = np.zeros((count, n_a + n_b + 1))
    for _chrom, _pos, called, alt, n_ind_a in _pair_counts(cfg, zarrs, chroms, samples_tsv, groups):
        if labels is None:
            labels = np.zeros((called.shape[1], count), dtype="f4")
            for p in range(count):
                labels[rng.permutation(called.shape[1])[:n_ind_a], p] = 1
        an_a, ac_a, an_b, ac_b = _labelled(called, alt, labels)
        for p in range(count):
            joint, pooled = _spectra(an_a[:, p], ac_a[:, p], an_b[:, p], ac_b[:, p], n_a, n_b)
            joints[p] += joint
            pooleds[p] += pooled
    write_tsv(out, NULL_COLUMNS, [{"permutation": first + p + 1, "chi2": _chi2(joints[p], pooleds[p])}
                                  for p in range(count)])


# ---- gather -----------------------------------------------------------------------------------
def gather(contrasts: list[str], pairdir: Path, outdir: Path, chunks: int) -> None:
    rows = []
    for c in contrasts:
        obs = read_tsv(pairdir / f"{c}.observed.tsv")[0]
        null = [r for k in range(1, chunks + 1) for r in read_tsv(pairdir / f"{c}.null{k}.tsv")]
        write_tsv(outdir / f"{c}.null.tsv", NULL_COLUMNS, null)
        values = np.array([float(r["chi2"]) for r in null])
        chi2 = float(obs["chi2"])
        rows.append({**{k: obs[k] for k in ("contrast", "n_a", "n_b", "sites", "chi2", "chi2_low", "chi2_high")},
                     "null_mean": float(values.mean()), "null_sd": float(values.std(ddof=1)) if len(values) > 1
                     else math.nan, "p_value": p_value(chi2, values), "permutations": len(values)})
    write_tsv(outdir / "panmixia.tsv", SUMMARY_COLUMNS, rows)


# ---- CLI --------------------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("observed", "permute"):
        c = sub.add_parser(name)
        c.add_argument("--config-json", required=True)
        c.add_argument("--zarrs", nargs="+", required=True, type=Path)
        c.add_argument("--chroms", nargs="+", required=True)
        c.add_argument("--samples", required=True, type=Path)
        c.add_argument("--contrast", required=True)
        if name == "observed":
            c.add_argument("--out-row", required=True, type=Path)
            c.add_argument("--out-spectrum", required=True, type=Path)
        else:
            c.add_argument("--chunk", required=True, type=int)
            c.add_argument("--observed", required=True, type=Path)
            c.add_argument("--out", required=True, type=Path)
    g = sub.add_parser("gather")
    g.add_argument("--contrasts", nargs="+", required=True)
    g.add_argument("--pairdir", required=True, type=Path)
    g.add_argument("--outdir", required=True, type=Path)
    g.add_argument("--chunks", required=True, type=int)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--contrasts", nargs="+", required=True)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--colors", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "gather":
        gather(a.contrasts, a.pairdir, a.outdir, a.chunks)
        return 0
    cfg = json.loads(a.config_json)
    if a.cmd == "observed":
        observed(cfg, a.zarrs, a.chroms, a.samples, a.contrast, a.out_row, a.out_spectrum)
    elif a.cmd == "permute":
        permute(cfg, a.zarrs, a.chroms, a.samples, a.contrast, a.chunk, a.observed, a.out)
    else:
        from .plots.panmixia import plot
        plot(cfg, a.contrasts, a.outdir, a.colors, a.figdir)
    return 0
