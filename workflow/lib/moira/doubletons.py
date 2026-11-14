"""Doubleton sharing between groups (rare variants as a sign of recent shared ancestry).

Every kept group is subsampled to the size of the smallest kept group (seed
derived from the global seed). On the `doubletons` filter-profile stage
(biallelic PASS SNPs, global callable mask), a doubleton is a site whose minor
allele is seen exactly twice among the subsampled individuals, with at least
`coverage` (default 80%) of those individuals genotyped. Two individuals share
a doubleton when both are heterozygous at it. The result of a pair of groups
is the mean number of doubletons shared per pair of individuals (pairs within
the group on the diagonal). Its standard error comes from a bootstrap over
individuals (`n_bootstrap` replicates, default 1000): pairs share individuals,
so the legacy SEM over pairs understated the uncertainty (register:
doubleton-bootstrap-se).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from itertools import combinations
from pathlib import Path

import numpy as np

from . import params
from .seeds import derive_seed, global_seed

DEFAULTS = {"profile": "doubletons", "coverage": 0.8, "n_bootstrap": 1000}


def settings(cfg: dict) -> dict:
    return params.settings(cfg, "doubletons", DEFAULTS)


def selected_chromosomes(cfg: dict) -> list[str]:
    return params.selected_chromosomes(cfg, settings(cfg))


def validate(cfg: dict) -> None:
    params.raise_if(params.problems(cfg, "doubletons", settings(cfg), positive=("n_bootstrap",),
                                    fractions={"coverage": (0, 1, True)}))


def subsample(cfg: dict, members: dict[str, list[str]]) -> list[tuple[str, str]]:
    """(code, group) of the individuals kept: n per group, n = smallest group.
    Each group draws with its own seed, so adding a group changes no other draw."""
    n = min(len(v) for v in members.values())
    out = []
    for g in sorted(members):
        rng = np.random.default_rng(derive_seed(global_seed(cfg), "doubletons", g))
        picked = sorted(rng.choice(sorted(members[g]), size=n, replace=False).tolist())
        out += [(c, g) for c in picked]
    return out


def write_subsample(cfg: dict, samples_tsv: Path, groups: list[str], out: Path) -> None:
    members: dict[str, list[str]] = {}
    for _v, c, g in (l.split("\t") for l in samples_tsv.read_text().splitlines()[1:] if l):
        if g in groups:
            members.setdefault(g, []).append(c)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("code\tgroup\n" + "".join(f"{c}\t{g}\n" for c, g in subsample(cfg, members)))


def min_called(coverage: float, n: int) -> int:
    """Smallest number of genotyped individuals that is at least `coverage` of n."""
    return math.ceil(coverage * n - 1e-9)


def _read_subsample(path: Path) -> list[tuple[str, str]]:
    with open(path, newline="") as fh:
        return [(r["code"], r["group"]) for r in csv.DictReader(fh, delimiter="\t")]


def shared_counts(cfg: dict, zarr_path: Path, chrom: str, chosen: list[tuple[str, str]],
                  block: int = 50_000) -> np.ndarray:
    """Individuals x individuals counts of shared doubletons on one chromosome."""
    import zarr

    s = settings(cfg)
    regions = (cfg.get("regions") or {}).get(s.get("region_set") or "", None)
    root = zarr.open(str(zarr_path), mode="r")
    names = [str(x) for x in root["samples"][:]]
    col = {n: i for i, n in enumerate(names)}
    idx = [col[c] for c, _g in chosen]
    pos = np.asarray(root["variants/POS"][:])
    keep = np.ones(len(pos), dtype=bool)
    if regions is not None:
        keep = np.zeros(len(pos), dtype=bool)
        for r in regions:
            if r["chrom"] == chrom:
                keep |= (pos >= r["start"]) & (pos <= r["end"])
    n = len(idx)
    need = min_called(s["coverage"], n)
    shared = np.zeros((n, n), dtype=np.int64)
    gt_store = root["calldata/GT"]
    for lo in range(0, len(pos), block):
        k = keep[lo:lo + block]
        if not k.any():
            continue
        gt = np.asarray(gt_store[lo:lo + block])[k][:, idx]  # sites x individuals x 2
        called = (gt >= 0).all(axis=2)  # individuals with both alleles called
        # allele counts over every called allele (a half-called genotype still counts), as in the legacy method
        n_alt, n_ref = (gt == 1).sum(axis=(1, 2)), (gt == 0).sum(axis=(1, 2))
        is_dbl = (np.minimum(n_alt, n_ref) == 2) & (called.sum(axis=1) >= need)
        het = (gt[is_dbl].sum(axis=2) == 1) & called[is_dbl]  # heterozygous individuals
        h = het.astype(np.int64)
        shared += h.T @ h
    np.fill_diagonal(shared, 0)
    return shared


def compute(cfg: dict, zarr_path: Path, chrom: str, subsample_tsv: Path, out: Path) -> None:
    shared = shared_counts(cfg, zarr_path, chrom, _read_subsample(subsample_tsv))
    out.parent.mkdir(parents=True, exist_ok=True)
    np.save(out, shared)


def _pair_mean(shared: np.ndarray, ia: np.ndarray, ib: np.ndarray | None) -> float:
    """Mean shared count over pairs of distinct individuals: within one draw
    (ib is None) or between two draws."""
    if ib is None:
        sub = shared[np.ix_(ia, ia)]
        k, l = np.triu_indices(len(ia), 1)
        distinct = ia[k] != ia[l]  # an individual drawn twice is not a pair
        return float(sub[k[distinct], l[distinct]].mean()) if distinct.any() else math.nan
    return float(shared[np.ix_(ia, ib)].mean())


def summarise(shared: np.ndarray, chosen: list[tuple[str, str]], n_bootstrap: int, seed: int) -> list[dict]:
    """Mean shared doubletons per pair of groups and its standard error from a
    bootstrap over individuals (individuals resampled with replacement within
    each group; one seed per pair of groups)."""
    groups = sorted({g for _c, g in chosen})
    idx = {g: np.array([i for i, (_c, x) in enumerate(chosen) if x == g]) for g in groups}
    rows = []
    for a in groups:
        for b in groups:
            within = a == b
            mean = _pair_mean(shared, idx[a], None if within else idx[b])
            rng = np.random.default_rng(derive_seed(seed, "doubletons-bootstrap", a, b))
            reps = []
            for _ in range(n_bootstrap):
                ra = rng.choice(idx[a], size=len(idx[a]), replace=True)
                rb = None if within else rng.choice(idx[b], size=len(idx[b]), replace=True)
                reps.append(_pair_mean(shared, ra, rb))
            reps = np.asarray([x for x in reps if not math.isnan(x)])
            se = float(reps.std(ddof=1)) if len(reps) > 1 else math.nan
            n_pairs = len(idx[a]) * (len(idx[a]) - 1) // 2 if within else len(idx[a]) * len(idx[b])
            rows.append({"group1": a, "group2": b, "mean_shared": mean, "se": se, "n_pairs": n_pairs})
    return rows


def _fmt(x) -> str:
    return "" if isinstance(x, float) and math.isnan(x) else format(float(x), ".10g")


def gather(cfg: dict, parts: list[Path], subsample_tsv: Path, outdir: Path) -> None:
    chosen = _read_subsample(subsample_tsv)
    total = sum(np.load(p) for p in parts)
    rows = summarise(total, chosen, settings(cfg)["n_bootstrap"], global_seed(cfg))
    outdir.mkdir(parents=True, exist_ok=True)
    with open(outdir / "doubletons.tsv", "w") as fh:
        fh.write("group1\tgroup2\tmean_shared\tse\tn_pairs\n")
        for r in rows:
            fh.write(f"{r['group1']}\t{r['group2']}\t{_fmt(r['mean_shared'])}\t{_fmt(r['se'])}\t{r['n_pairs']}\n")


def plot(cfg: dict, outdir: Path, colors_tsv: Path, figdir: Path) -> None:
    from .figures import new_figure, read_colors, save_figure, set_title

    with open(outdir / "doubletons.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    groups = sorted({r["group1"] for r in rows})
    by = {(r["group1"], r["group2"]): r for r in rows}
    labels = {g: v["label"] for g, v in read_colors(colors_tsv).items()}
    m = np.array([[float(by[(a, b)]["mean_shared"] or "nan") for b in groups] for a in groups])
    fig, ax = new_figure("single", height_mm=80)
    im = ax.imshow(m, cmap="viridis", vmin=0)
    for i in range(len(groups)):
        for j in range(len(groups)):
            if not np.isnan(m[i, j]):
                ax.text(j, i, f"{m[i, j]:.1f}", ha="center", va="center", fontsize=5,
                        color="white" if m[i, j] < np.nanmax(m) * 0.6 else "black")
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([labels.get(g, g) for g in groups], rotation=45, ha="right")
    ax.set_yticks(range(len(groups)))
    ax.set_yticklabels([labels.get(g, g) for g in groups])
    fig.colorbar(im, ax=ax, label="Shared doubletons per pair of individuals", shrink=0.8)
    set_title(ax, "Doubleton sharing", cfg)
    save_figure(fig, figdir, "doubletons_heatmap",
                {"group1": [r["group1"] for r in rows], "group2": [r["group2"] for r in rows],
                 "mean_shared": [r["mean_shared"] for r in rows], "se": [r["se"] for r in rows],
                 "n_pairs": [r["n_pairs"] for r in rows]}, cfg)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("subsample")
    s.add_argument("--config-json", required=True)
    s.add_argument("--samples", required=True, type=Path)
    s.add_argument("--groups", nargs="+", required=True)
    s.add_argument("--out", required=True, type=Path)
    c = sub.add_parser("compute")
    c.add_argument("--config-json", required=True)
    c.add_argument("--zarr", required=True, type=Path)
    c.add_argument("--chrom", required=True)
    c.add_argument("--subsample", required=True, type=Path)
    c.add_argument("--out", required=True, type=Path)
    g = sub.add_parser("gather")
    g.add_argument("--config-json", required=True)
    g.add_argument("--parts", nargs="+", required=True, type=Path)
    g.add_argument("--subsample", required=True, type=Path)
    g.add_argument("--outdir", required=True, type=Path)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--colors", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "subsample":
        write_subsample(json.loads(a.config_json), a.samples, a.groups, a.out)
    elif a.cmd == "compute":
        compute(json.loads(a.config_json), a.zarr, a.chrom, a.subsample, a.out)
    elif a.cmd == "gather":
        gather(json.loads(a.config_json), a.parts, a.subsample, a.outdir)
    else:
        plot(json.loads(a.config_json), a.outdir, a.colors, a.figdir)
    return 0
