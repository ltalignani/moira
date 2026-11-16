"""Reading genotypes from a zarr data stage by blocks of sites (memory bounded
by the block size, not by chromosome length), optionally restricted to a region set."""
from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path

import numpy as np


def sample_names(root) -> list[str]:
    return [str(x) for x in root["samples"][:]]


def in_regions(pos: np.ndarray, chrom: str, regions: list[dict] | None) -> np.ndarray:
    """True for positions inside any region of `chrom` (all True without regions)."""
    if regions is None:
        return np.ones(len(pos), dtype=bool)
    keep = np.zeros(len(pos), dtype=bool)
    for r in regions:
        if r["chrom"] == chrom:
            keep |= (pos >= r["start"]) & (pos <= r["end"])
    return keep


def region_mask(regions: list[dict] | None, chrom: str, length: int) -> np.ndarray | None:
    """Per-base booleans (index = position - 1) inside any region of `chrom`;
    None without regions."""
    if regions is None:
        return None
    inside = np.zeros(length, dtype=bool)
    for r in regions:
        if r["chrom"] == chrom:
            inside[r["start"] - 1:r["end"]] = True
    return inside


def gt_blocks(zarr_path: Path, chrom: str, regions: list[dict] | None,
              block: int = 50_000) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """(positions, GT sites x samples x 2) of the kept sites, block by block."""
    import zarr

    root = zarr.open(str(zarr_path), mode="r")
    pos = np.asarray(root["variants/POS"][:])
    keep = in_regions(pos, chrom, regions)
    gt_store = root["calldata/GT"]
    for lo in range(0, len(pos), block):
        k = keep[lo:lo + block]
        if k.any():
            yield pos[lo:lo + block][k], np.asarray(gt_store[lo:lo + block])[k]


def group_columns(names: list[str], group_of: dict[str, str], groups, source: Path, analysis: str) -> list[list[int]]:
    """Per group, the columns of its samples among `names` (the samples of one
    data stage); fails when a group has none."""
    out = [[j for j, n in enumerate(names) if group_of.get(n) == g] for g in groups]
    for g, ix in zip(groups, out):
        if not ix:
            raise SystemExit(f"{analysis}: group '{g}' has no sample in {source}")
    return out


def open_samples(zarr_path: Path) -> list[str]:
    import zarr
    return sample_names(zarr.open(str(zarr_path), mode="r"))


def contrast_genotypes(zarr_path: Path, chrom: str, regions: list[dict] | None, groups: tuple[str, str],
                   group_of: dict[str, str], analysis: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(positions, GT of A, GT of B) of the kept sites of one chromosome, whole."""
    idx = group_columns(open_samples(zarr_path), group_of, groups, zarr_path, analysis)
    pos, gt_a, gt_b = [], [], []
    for p, gt in gt_blocks(zarr_path, chrom, regions):
        pos.append(p)
        gt_a.append(gt[:, idx[0]])
        gt_b.append(gt[:, idx[1]])
    if not pos:
        empty = np.zeros((0, 0, 2), dtype="i1")
        return np.zeros(0, dtype="i8"), empty, empty
    return np.concatenate(pos), np.concatenate(gt_a), np.concatenate(gt_b)
