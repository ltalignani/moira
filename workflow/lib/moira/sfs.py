"""Site frequency spectrum building blocks shared by the spectrum-based analyses
(Stairway Plot 2, panmixia test): hypergeometric projection of sites to a fixed
number of chromosomes, and the default projected sample size."""
from __future__ import annotations

import math

import numpy as np

KEEP_FRACTION = 0.9  # default projection: the largest n keeping this share of polymorphic sites


def choose_projection(an, fraction: float = KEEP_FRACTION) -> int:
    """The largest n such that at least `fraction` of the sites have n or more
    called chromosomes."""
    ordered = sorted(an, reverse=True)
    k = math.ceil(fraction * len(ordered) - 1e-9)
    return int(ordered[max(k, 1) - 1])


def projection_size(an, fixed: int | None, what: str, minimum: int, hint: str) -> int:
    """n for one group: `fixed` if set, else choose_projection(an); fails when no
    site reaches it or when it is under `minimum` (`hint` says what to change)."""
    an = np.asarray(an)
    n = fixed or choose_projection(an)
    if n > an.max():
        raise SystemExit(f"{what}: projection is {n}, but no site has more than {int(an.max())} called chromosomes")
    if n < minimum:
        raise SystemExit(f"{what}: projected sample size {n} is under {minimum}; {hint}")
    return int(n)


def _log_factorials(top: int) -> np.ndarray:
    return np.concatenate([[0.0], np.cumsum(np.log(np.arange(1, top + 1)))])


def hypergeometric_rows(total, hits, n: int) -> np.ndarray:
    """Row s: probabilities of drawing 0..n copies when drawing n of total[s]
    chromosomes, hits[s] of which carry the allele (requires total >= n)."""
    total, hits = np.asarray(total, dtype="i8"), np.asarray(hits, dtype="i8")
    out = np.zeros((len(total), n + 1))
    if not len(total):
        return out
    lf = _log_factorials(int(total.max()))
    k = np.arange(n + 1)[None, :]
    t, h = total[:, None], hits[:, None]
    ok = (k <= h) & (n - k <= t - h)
    kk = np.where(ok, k, 0)
    m = np.where(ok, h - kk, 0)
    rest = np.where(ok, t - h - (n - kk), 0)
    logp = (lf[h] - lf[kk] - lf[m]) + (lf[t - h] - lf[n - kk] - lf[rest]) \
        - (lf[t] - lf[n] - lf[t - n])
    out[ok] = np.exp(logp[ok])
    return out


def project(an, count, n: int) -> np.ndarray:
    """Expected SFS (bins 0..n) after projecting each site, `count` copies of the
    allele among `an` chromosomes, to n chromosomes (hypergeometric); sites with
    an < n are dropped."""
    an, count = np.asarray(an, dtype="i8"), np.asarray(count, dtype="i8")
    keep = an >= n
    if not keep.any():
        return np.zeros(n + 1)
    pairs, counts = np.unique(np.column_stack([an[keep], count[keep]]), axis=0, return_counts=True)
    return counts @ hypergeometric_rows(pairs[:, 0], pairs[:, 1], n)
