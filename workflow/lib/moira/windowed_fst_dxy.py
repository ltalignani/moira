"""Hudson Fst and Dxy between two population groups in windows of SNPs
(scikit-allel2).

Input: the `windowed_fst_dxy` filter-profile stage (biallelic PASS SNPs, global
callable mask), restricted to the region set if given. Sites kept for a
contrast: segregating in its two groups together with a pooled minor allele
frequency above `min_maf` (strict, the reference method's rule). Windows of `window_snps` kept sites
moving by `step_snps`, complete windows only. Fst: Hudson, the ratio of the
summed numerators and denominators of the window. Dxy: the summed per-site
divergence between the groups over the callable bases (global mask, region
set) between the window's first and last SNP; sites under the frequency filter
add no divergence while their bases stay in the denominator, as in the
reference method, which lowers Dxy slightly (divergence windowed-fst-hudson).
Each contrast is computed once (A before B). One job per contrast and
chromosome, then one gather per contrast.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from . import params
from .genotypes import contrast_genotypes, region_mask
from .groups import contrast_groups
from .inputcheck import chromosome_lengths
from .mask import load_bool_array, mask_path, read_samples
from .tables import concat_tsv, write_tsv

DEFAULTS = {"profile": "windowed_fst_dxy", "window_snps": 1000, "step_snps": 500, "min_maf": 0.01}
ANALYSIS = params.Analysis("windowed_fst_dxy", DEFAULTS)

COLUMNS = ["contrast", "chrom", "start", "end", "snp_count", "callable_bases", "fst", "dxy"]


def validate(cfg: dict) -> None:
    found = ANALYSIS.problems(cfg, positive=("window_snps", "step_snps"))
    m = ANALYSIS.settings(cfg)["min_maf"]
    if not isinstance(m, (int, float)) or isinstance(m, bool) or not 0 <= m < 0.5:
        found.append(f"params.windowed_fst_dxy.min_maf: must be in [0, 0.5) (got {m!r})")
    params.raise_if(found)


def window_bounds(n_sites: int, size: int, step: int) -> list[tuple[int, int]]:
    """[start, stop) indices of the complete windows of `size` sites, every `step`."""
    return [(lo, lo + size) for lo in range(0, n_sites - size + 1, step)]


def keep_sites(ac_a: np.ndarray, ac_b: np.ndarray, min_maf: float) -> np.ndarray:
    """Sites segregating in the two groups together whose pooled minor allele frequency exceeds `min_maf`."""
    ac = np.asarray(ac_a) + np.asarray(ac_b)
    n = ac.sum(axis=1)
    minor = ac.min(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        maf = np.where(n > 0, minor / np.maximum(n, 1), 0.0)
    return (minor > 0) & (maf > min_maf)


def windowed_dxy(pos: np.ndarray, per_site: np.ndarray, bounds: list[tuple[int, int]],
                 callable_: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(Dxy, callable bases) per window: the summed per-site divergence over the
    callable bases from the window's first to last SNP (callable_[i] = base i + 1)."""
    cum = np.concatenate([[0], np.cumsum(callable_)])
    bases = np.array([cum[pos[hi - 1]] - cum[pos[lo] - 1] for lo, hi in bounds], dtype="i8")
    sums = np.array([np.nansum(per_site[lo:hi]) for lo, hi in bounds])
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(bases > 0, sums / np.maximum(bases, 1), np.nan), bases


def _callable(cfg: dict, chrom: str) -> np.ndarray:
    length = chromosome_lengths(cfg)[chrom]
    mask = mask_path(cfg, "windowed_fst_dxy", chrom)
    out = load_bool_array(mask, length, chrom) if mask else np.ones(length, dtype=bool)
    inside = region_mask(ANALYSIS.regions(cfg), chrom, length)
    return out & inside if inside is not None else out


def _counts(gt: np.ndarray) -> np.ndarray:
    return np.column_stack([(gt == 0).sum(axis=(1, 2)), (gt == 1).sum(axis=(1, 2))])


def compute_chromosome(cfg: dict, zarr: Path, chrom: str, samples_tsv: Path, contrast: str, out: Path) -> None:
    import allel2

    s = ANALYSIS.settings(cfg)
    groups = contrast_groups(contrast)
    group_of = {c: g for _v, c, g in read_samples(samples_tsv)}
    pos, gt_a, gt_b = contrast_genotypes(zarr, chrom, ANALYSIS.regions(cfg), groups, group_of, "windowed_fst_dxy")
    rows = []
    if len(pos):
        ac_a, ac_b = _counts(gt_a), _counts(gt_b)
        keep = keep_sites(ac_a, ac_b, s["min_maf"])
        pos, ac_a, ac_b = pos[keep], ac_a[keep], ac_b[keep]
        bounds = window_bounds(len(pos), s["window_snps"], s["step_snps"])
        if bounds:
            num, den = allel2.hudson_fst(ac_a, ac_b)
            per_site = allel2.mean_pairwise_difference_between(ac_a, ac_b)
            dxy, bases = windowed_dxy(pos, per_site, bounds, _callable(cfg, chrom))
            for (lo, hi), d, b in zip(bounds, dxy, bases):
                rows.append({"contrast": contrast, "chrom": chrom, "start": int(pos[lo]), "end": int(pos[hi - 1]),
                             "snp_count": hi - lo, "callable_bases": int(b),
                             "fst": float(np.nansum(num[lo:hi]) / np.nansum(den[lo:hi])), "dxy": float(d)})
    write_tsv(out, COLUMNS, rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("compute")
    c.add_argument("--config-json", required=True)
    c.add_argument("--zarr", required=True, type=Path)
    c.add_argument("--chrom", required=True)
    c.add_argument("--samples", required=True, type=Path)
    c.add_argument("--contrast", required=True)
    c.add_argument("--out", required=True, type=Path)
    g = sub.add_parser("gather")
    g.add_argument("--parts", nargs="+", required=True, type=Path)
    g.add_argument("--out", required=True, type=Path)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--contrasts", nargs="+", required=True)
    p.add_argument("--tables", nargs="+", required=True, type=Path)
    p.add_argument("--colors", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "compute":
        compute_chromosome(json.loads(a.config_json), a.zarr, a.chrom, a.samples, a.contrast, a.out)
    elif a.cmd == "gather":
        concat_tsv(a.parts, a.out)
    else:
        from .plots.selection_scans import plot_windowed
        plot_windowed(json.loads(a.config_json), dict(zip(a.contrasts, a.tables)), a.colors, a.figdir)
    return 0
