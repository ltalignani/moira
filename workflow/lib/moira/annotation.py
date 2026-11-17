"""Selection annotation (optional module): outliers of the selection statistics,
XP-EHH peaks, nearest genes from snpEff and the gene lists of the manual
enrichment step.

Statistics: H12 per window (pooled over groups), |XP-EHH| per SNP (standardised
score, pooled over contrasts), BayPass XtXst per SNP (genome-wide) and BayPass
|C2| per SNP (pooled over contrasts). The threshold of a statistic is the
`percentiles[statistic]` percentile (numpy, linear interpolation, default 99) of
its pooled values; a value at or above it is an outlier. Absolute values are
used for XP-EHH and C2 only to rank; tables keep the signed value.
XP-EHH peaks: per contrast and chromosome, the outlier SNPs by decreasing
|XP-EHH|, each kept when more than `peak_spacing` bases (default 200 kb) from
every peak already kept.
Nearest genes: `snpEff closest` on a database built from input.annotation (GFF3)
and input.reference; every gene at the minimal distance is kept (one table row
per gene), a leading "gene:" is removed from the identifiers.
Gene lists (one identifier per line, no header): per group H12; per contrast
A_vs_B of XP-EHH or BayPass, H12 (outliers of A or B, when both groups have
H12), XP-EHH, BayPass (C2) and their three-way intersection when the three
methods ran on it; BayPass XtXst; the union of every outlier gene; the
background (every gene of the GFF3).
The thresholds report gives per statistic the percentile, the threshold, the
numbers of values and outliers, the peak spacing (XP-EHH) and why a statistic
has no value (its analysis did not run).
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import NamedTuple

import numpy as np

from . import params
from .groups import contrast_groups
from .tables import read_tsv, write_tsv


class Statistic(NamedTuple):
    scope_column: str | None  # group or contrast column of its tables; None: one genome-wide set
    value_column: str
    absolute: bool  # ranked on |value|
    pooled: str  # what its threshold is pooled over
    analysis: str  # the analysis producing it
    table: str  # name of its annotated outlier table
    windows: bool  # outliers are windows (start, end) rather than SNPs (pos)


STATS = {
    "h12": Statistic("group", "h12", False, "pooled over groups", "h12", "h12_outliers", True),
    "xpehh": Statistic("contrast", "xpehh", True, "pooled over contrasts", "xpehh", "xpehh_outliers", False),
    "xtxst": Statistic(None, "XtXst", False, "genome-wide", "baypass", "xtxst_outliers", False),
    "c2": Statistic("contrast", "C2", True, "pooled over contrasts", "baypass", "c2_outliers", False),
}
STATISTICS = tuple(STATS)
TABLE_NAMES = [*(st.table for st in STATS.values()), "xpehh_peaks"]
DEFAULTS = {"percentiles": dict.fromkeys(STATISTICS, 99), "peak_spacing": 200_000}
ANALYSIS = params.Analysis("selection_annotation", DEFAULTS)
METHODS = ("h12", "xpehh", "baypass")  # analyses whose outliers are annotated
THRESHOLD_COLUMNS = ["statistic", "scope", "percentile", "threshold", "n_values", "n_outliers", "peak_spacing",
                     "note"]
OUTLIER_COLUMNS = ["id", "statistic", "scope", "chrom", "start", "end", "value", "peak"]
GENOME = "moira"  # name of the snpEff database
SCOPE_ALL = "all"


def percentiles(cfg: dict) -> dict:
    return {**DEFAULTS["percentiles"], **(ANALYSIS.settings(cfg).get("percentiles") or {})}


def validate(cfg: dict) -> None:
    s = ANALYSIS.settings(cfg)
    found = ANALYSIS.problems(cfg, positive=("peak_spacing",), region_set=False)
    for key, v in (s.get("percentiles") or {}).items():
        if key not in STATISTICS:
            found.append(f"params.selection_annotation.percentiles: unknown statistic '{key}' "
                         f"(known: {', '.join(STATISTICS)})")
        elif isinstance(v, bool) or not isinstance(v, (int, float)) or not 0 < v <= 100:
            found.append(f"params.selection_annotation.percentiles.{key}: must be a number in (0, 100] (got {v!r})")
    params.raise_if(found)


# ---- thresholds, outliers, peaks ------------------------------------------------
def _span(row: dict) -> tuple[int, int]:
    if "pos" in row:
        return int(row["pos"]), int(row["pos"])
    return int(row["start"]), int(row["end"])


def outliers(statistic: str, tables: dict[str, list[dict]], pct: float) -> tuple[dict, list[dict]]:
    """Pooled threshold of `statistic` over `tables` ({scope: rows}) and its
    outliers ({statistic, scope, chrom, start, end, value}) in input order.
    Rows with an empty value are left out."""
    st = STATS[statistic]
    col = st.value_column
    entries = [(scope, r, float(r[col])) for scope, rows in tables.items() for r in rows if r[col] != ""]
    ranks = np.array([abs(v) if st.absolute else v for _, _, v in entries], dtype=float)
    threshold = float(np.percentile(ranks, pct)) if len(ranks) else None
    out = []
    if threshold is not None:
        for (scope, r, v), rank in zip(entries, ranks, strict=True):
            if rank >= threshold:
                start, end = _span(r)
                out.append({"statistic": statistic, "scope": scope, "chrom": r["chrom"], "start": start,
                            "end": end, "value": v})
    report = {"statistic": statistic, "scope": st.pooled, "percentile": pct, "threshold": threshold,
              "n_values": len(ranks), "n_outliers": len(out), "peak_spacing": None, "note": ""}
    return report, out


def peaks(xpehh_outliers: list[dict], spacing: int) -> list[dict]:
    """XP-EHH peaks per contrast and chromosome (order of first appearance), by
    position: the strongest outliers more than `spacing` bases from each other."""
    groups: dict[tuple, list[dict]] = {}
    for o in xpehh_outliers:
        groups.setdefault((o["scope"], o["chrom"]), []).append(o)
    out = []
    for members in groups.values():
        kept: list[dict] = []
        for o in sorted(members, key=lambda o: -abs(o["value"])):
            if all(abs(o["start"] - k["start"]) > spacing for k in kept):
                kept.append(o)
        out += sorted(kept, key=lambda o: o["start"])
    return out


# ---- snpEff ---------------------------------------------------------------------
def gene_id(raw: str) -> str:
    return raw.removeprefix("gene:")


def parse_closest(lines) -> dict[int, tuple[int | None, list[str]]]:
    """{outlier id: (distance, genes)} from `snpEff closest -bed` lines (BED name
    "id;distance;marker,...;marker,..."; a marker "Gene:<ID>:<biotype>"). No
    marker: (None, [])."""
    out = {}
    for line in lines:
        line = line.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")[3].split(";")
        genes: list[str] = []
        for marker in fields[2:]:
            for part in marker.split(","):
                if part.startswith("Gene:"):
                    g = gene_id(part.removeprefix("Gene:").rsplit(":", 1)[0])
                    if g not in genes:
                        genes.append(g)
        out[int(fields[0])] = (int(fields[1]) if len(fields) > 1 and fields[1] != "" else None, genes)
    return out


def _open_text(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def gff_genes(path: Path) -> list[str]:
    """Identifiers (ID attribute, "gene:" removed) of every gene feature of a
    GFF3, sorted."""
    genes = set()
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) == 9 and f[2] == "gene":
                attrs = dict(a.split("=", 1) for a in f[8].split(";") if "=" in a)
                if "ID" in attrs:
                    genes.add(gene_id(attrs["ID"]))
    return sorted(genes)


def build_db(annotation: Path, reference: Path, dbdir: Path, mem_mb: int) -> None:
    """snpEff database GENOME in `dbdir` (snpEff.config, data/GENOME/) from the
    GFF3 (copied) and the reference FASTA (linked)."""
    data = Path(dbdir) / "data" / GENOME
    if data.exists():
        shutil.rmtree(data)
    data.mkdir(parents=True)
    gz = ".gz" if str(annotation).endswith(".gz") else ""
    shutil.copyfile(annotation, data / f"genes.gff{gz}")
    ref = Path(reference).resolve()
    os.symlink(ref, data / ("sequences.fa.gz" if ref.suffix == ".gz" else "sequences.fa"))
    config = Path(dbdir) / "snpEff.config"
    config.write_text(f"data.dir = ./data/\n{GENOME}.genome : {GENOME}\n")
    subprocess.run(["snpEff", f"-Xmx{mem_mb}m", "build", "-gff3", "-noCheckCds", "-noCheckProtein", "-v",
                    "-config", str(config.resolve()), "-dataDir", str((Path(dbdir) / "data").resolve()), GENOME],
                   check=True, stdout=sys.stderr)


# ---- gene lists -----------------------------------------------------------------
def list_names(h12_groups: list[str], xpehh_contrasts: list[str], baypass_contrasts: list[str]) -> list[str]:
    """Names of the gene lists (file stems) given the groups and contrasts each
    method ran on."""
    names = [f"{g}.h12" for g in h12_groups]
    for c in sorted(set(xpehh_contrasts) | set(baypass_contrasts)):
        has = {"h12": all(g in h12_groups for g in contrast_groups(c)), "xpehh": c in xpehh_contrasts,
               "baypass": c in baypass_contrasts}
        names += [f"{c}.{m}" for m in METHODS if has[m]]
        if all(has.values()):
            names.append(f"{c}.intersection")
    if baypass_contrasts:
        names.append("baypass_xtxst")
    return [*names, "union", "background"]


def gene_lists(genes: dict[tuple, set], h12_groups: list[str], xpehh_contrasts: list[str],
               baypass_contrasts: list[str], background: list[str]) -> dict[str, list[str]]:
    """{list name: sorted genes}; `genes` maps (statistic, scope) to the genes of
    its outliers."""
    def get(stat, scope):
        return genes.get((stat, scope), set())

    lists: dict[str, set] = {}
    for name in list_names(h12_groups, xpehh_contrasts, baypass_contrasts):
        scope, _, kind = name.rpartition(".")
        if kind == "h12" and "_vs_" in scope:
            lists[name] = set().union(*(get("h12", g) for g in contrast_groups(scope)))
        elif kind == "h12":
            lists[name] = get("h12", scope)
        elif kind == "xpehh":
            lists[name] = get("xpehh", scope)
        elif kind == "baypass":
            lists[name] = get("c2", scope)
        elif kind == "intersection":
            lists[name] = lists[f"{scope}.h12"] & lists[f"{scope}.xpehh"] & lists[f"{scope}.baypass"]
        elif name == "baypass_xtxst":
            lists[name] = get("xtxst", SCOPE_ALL)
    lists["union"] = set().union(*genes.values())
    out = {k: sorted(v) for k, v in lists.items()}
    out["background"] = list(background)
    return out


# ---- CLI ------------------------------------------------------------------------
def _scoped(statistic: str, paths: list[Path]) -> dict[str, list[dict]]:
    scope_col = STATS[statistic].scope_column
    tables: dict[str, list[dict]] = {}
    for p in paths:
        for r in read_tsv(p):
            tables.setdefault(r[scope_col] if scope_col else SCOPE_ALL, []).append(r)
    return tables


def cmd_outliers(a) -> None:
    cfg = json.loads(a.config_json)
    pct = percentiles(cfg)
    spacing = ANALYSIS.settings(cfg)["peak_spacing"]
    inputs = {"h12": a.h12, "xpehh": a.xpehh, "xtxst": a.xtx, "c2": a.c2}
    reports, rows = [], []
    for stat in STATISTICS:
        report, out = outliers(stat, _scoped(stat, inputs[stat]), pct[stat])
        if not inputs[stat]:
            report["note"] = f"analysis {STATS[stat].analysis} did not run"
        peak_keys = set()
        if stat == "xpehh":
            report["peak_spacing"] = spacing
            peak_keys = {(o["scope"], o["chrom"], o["start"]) for o in peaks(out, spacing)}
        reports.append(report)
        rows += [{**o, "peak": (o["scope"], o["chrom"], o["start"]) in peak_keys if stat == "xpehh" else ""}
                 for o in out]
        print(f"{stat}: threshold {report['threshold']} (percentile {pct[stat]}, {report['scope']}), "
              f"{len(out)} outliers of {report['n_values']} values", file=sys.stderr)
    for i, r in enumerate(rows):
        r["id"] = i
    write_tsv(a.thresholds, THRESHOLD_COLUMNS, reports)
    write_tsv(a.table, OUTLIER_COLUMNS, rows)
    Path(a.bed).write_text("".join(f"{r['chrom']}\t{r['start'] - 1}\t{r['end']}\t{r['id']}\n" for r in rows))


NO_GENE = (None, [])  # closest result of an outlier without any gene


def _annotated(stat: str, rows: list[dict], closest: dict) -> list[dict]:
    st = STATS[stat]
    out = []
    for r in rows:
        distance, genes = closest.get(int(r["id"]), NO_GENE)
        base = {**({st.scope_column: r["scope"]} if st.scope_column else {}), "chrom": r["chrom"],
                **({"start": r["start"], "end": r["end"]} if st.windows else {"pos": r["start"]}),
                st.value_column: r["value"], "distance": distance}
        out += [{**base, "gene": g} for g in genes] or [{**base, "gene": "", "distance": None}]
    return out


def _columns(stat: str) -> list[str]:
    st = STATS[stat]
    return [*([st.scope_column] if st.scope_column else []), "chrom", *(("start", "end") if st.windows else ("pos",)),
            st.value_column, "gene", "distance"]


def cmd_annotate(a) -> None:
    rows = read_tsv(a.outliers)
    with open(a.closest) as fh:
        closest = parse_closest(fh)
    outdir, listdir = Path(a.outdir), Path(a.listdir)
    genes: dict[tuple, set] = {}
    for stat, st in STATS.items():
        mine = [r for r in rows if r["statistic"] == stat]
        write_tsv(outdir / f"{st.table}.tsv", _columns(stat), _annotated(stat, mine, closest))
        if stat == "xpehh":
            write_tsv(outdir / "xpehh_peaks.tsv", _columns(stat),
                      _annotated(stat, [r for r in mine if r["peak"] == "True"], closest))
        for r in mine:
            genes.setdefault((stat, r["scope"]), set()).update(closest.get(int(r["id"]), NO_GENE)[1])
    lists = gene_lists(genes, a.h12_groups, a.xpehh_contrasts, a.baypass_contrasts, gff_genes(a.annotation))
    listdir.mkdir(parents=True, exist_ok=True)
    for name, members in lists.items():
        (listdir / f"{name}.txt").write_text("".join(f"{g}\n" for g in members))
        print(f"gene list {name}: {len(members)} genes", file=sys.stderr)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build-db")
    b.add_argument("--annotation", type=Path, required=True)
    b.add_argument("--reference", type=Path, required=True)
    b.add_argument("--dbdir", type=Path, required=True)
    b.add_argument("--mem-mb", type=int, required=True)
    o = sub.add_parser("outliers")
    o.add_argument("--config-json", required=True)
    for opt in ("--h12", "--xpehh", "--xtx", "--c2"):
        o.add_argument(opt, type=Path, nargs="*", default=[])
    o.add_argument("--thresholds", type=Path, required=True)
    o.add_argument("--table", type=Path, required=True)
    o.add_argument("--bed", type=Path, required=True)
    n = sub.add_parser("annotate")
    n.add_argument("--outliers", type=Path, required=True)
    n.add_argument("--closest", type=Path, required=True)
    n.add_argument("--annotation", type=Path, required=True)
    for opt in ("--h12-groups", "--xpehh-contrasts", "--baypass-contrasts"):
        n.add_argument(opt, nargs="*", default=[])
    n.add_argument("--outdir", type=Path, required=True)
    n.add_argument("--listdir", type=Path, required=True)
    a = ap.parse_args(argv)
    if a.cmd == "build-db":
        build_db(a.annotation, a.reference, a.dbdir, a.mem_mb)
    elif a.cmd == "outliers":
        cmd_outliers(a)
    else:
        cmd_annotate(a)
    return 0
