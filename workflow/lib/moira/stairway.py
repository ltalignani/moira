"""Stairway Plot 2: Ne through time per population group from its site frequency
spectrum (SFS).

Moira computes the SFS itself, on the group's biallelic stage, callable mask and
region set: every site is projected (hypergeometric) to n chromosomes, n being by
default the largest size keeping at least 90% of the group's polymorphic sites.
The SFS is folded unless input.vcf.ancestral names the ancestral-allele INFO field;
then it is unfolded on the derived allele and sites whose ancestral allele is
missing or matches neither allele are dropped and counted. L is the group's
callable length.

Stairway's Java classes are called directly: each training call (input x number of
breakpoints) is one job with a seed derived from the global seed; the gather step
lets Stairpainter choose the number of breakpoints and builds the summary with
Stairway's summary class. Stairway's input files are all copies of the one SFS (the
randomness lies in the training/testing split of each call), so one file serves
every call.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import urllib.request
import zipfile
from pathlib import Path
from typing import NamedTuple

import numpy as np

from . import params
from .genotypes import in_regions
from .inputcheck import chromosome_lengths
from .mask import load_bool_array
from .seeds import derive_seed, global_seed
from .tables import read_tsv, write_tsv

DEFAULTS = {"projection": None, "pct_training": 0.67, "ninput": 200, "nrand": None, "smallest_bin": 1,
            "largest_bin": None, "theta_upper_bound": 0.2, "dimension_factor": 2000,
            "min_success_fraction": 0.9, "retries": 5, "time_scale": "log", "archive": None,
            "install_dir": None}
ANALYSIS = params.Analysis("stairway_plot", DEFAULTS)

KEEP_FRACTION = 0.9  # default projection: the largest n keeping this share of polymorphic sites
MIN_PROJECTION = 5  # below, the quartiles of n-1 collide (or reach 0)
QUARTILES = 4  # default numbers of breakpoints: the quartiles of n-1
TIME_SCALES = ("log", "linear")

# Stairway Plot v2.2, pinned: the archive of the commit that published it, checked by SHA-256
VERSION = "2.2"
ARCHIVE = f"stairway_plot_v{VERSION}.zip"
COMMIT = "b4f5e300b2b3a840c413366ba57a598eb6edc54c"
SHA256 = "6adccc8e5aae34fb2eef1e7bceef25cbfd8968ee138f14553c182975b79ee7dd"
URL = f"https://raw.githubusercontent.com/xiaoming-liu/stairway-plot-v2/{COMMIT}/{ARCHIVE}"
JARS = ("swarmops.jar", "gral-core-0.11.jar", "VectorGraphics2D-0.9.3.jar")

SPECTRUM_COLUMNS = ["group", "n", "folded", "bin", "sites", "polymorphic_sites", "retained_sites",
                    "dropped_ancestral", "callable_length"]
SUMMARY_COLUMNS = ["generation", "year", "ne", "ne_low", "ne_high"]
TRAINING_COLUMNS = ["nrand", "breakpoints", "runs", "succeeded", "average_loglik", "median_loglik", "chosen"]


def _is_int(x) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)


def validate(cfg: dict) -> None:
    s = ANALYSIS.settings(cfg)
    found = ANALYSIS.problems(cfg, positive=("ninput", "smallest_bin", "dimension_factor"),
                              non_negative=("retries",),
                              fractions={"pct_training": (0, 1, False), "min_success_fraction": (0, 1, True)})
    p = s["projection"]
    if p is not None and (not _is_int(p) or p < MIN_PROJECTION):
        found.append(f"params.stairway_plot.projection: must be null or an integer >= {MIN_PROJECTION} "
                     f"(got {p!r})")
    nr = s["nrand"]
    if nr is not None and (not isinstance(nr, list) or not nr or not all(_is_int(k) and k > 0 for k in nr)
                           or len(set(nr)) != len(nr)):
        found.append(f"params.stairway_plot.nrand: must be null or a list of distinct positive integers "
                     f"(got {nr!r})")
    lb = s["largest_bin"]
    if lb is not None and (not _is_int(lb) or not _is_int(s["smallest_bin"]) or lb < s["smallest_bin"]):
        found.append(f"params.stairway_plot.largest_bin: must be null or an integer >= smallest_bin (got {lb!r})")
    t = s["theta_upper_bound"]
    if not isinstance(t, (int, float)) or isinstance(t, bool) or t <= 0:
        found.append(f"params.stairway_plot.theta_upper_bound: must be a positive number (got {t!r})")
    if s["time_scale"] not in TIME_SCALES:
        found.append(f"params.stairway_plot.time_scale: must be one of {', '.join(TIME_SCALES)} "
                     f"(got {s['time_scale']!r})")
    params.raise_if(found)


# ---- installation -----------------------------------------------------------------------------
def install_path(cfg: dict, scratch: Path) -> Path:
    s = ANALYSIS.settings(cfg)
    return Path(s["install_dir"] or Path(scratch) / "stairway_plot") / f"stairway_plot_v{VERSION}-{SHA256[:12]}"


def install(archive: str | None, dest: Path, marker: Path) -> None:
    """Stairway's classes and libraries (the archive's stairway_plot_es folder) in
    `dest`, from a local copy of the pinned archive (the file, or a folder holding
    it) or downloaded from GitHub; the archive must match the pinned SHA-256."""
    if archive:
        src = Path(archive)
        data = (src / ARCHIVE if src.is_dir() else src).read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=120) as resp:
            data = resp.read()
    digest = hashlib.sha256(data).hexdigest()
    if digest != SHA256:
        raise SystemExit(f"stairway_plot: {archive or URL} has SHA-256 {digest}, not the pinned {SHA256} "
                         f"of Stairway Plot v{VERSION}")
    dest.mkdir(parents=True, exist_ok=True)
    prefix = f"stairway_plot_v{VERSION}/stairway_plot_es/"
    with zipfile.ZipFile(io.BytesIO(data)) as zf:
        for name in zf.namelist():
            if name.startswith(prefix) and not name.endswith("/"):
                (dest / name[len(prefix):]).write_bytes(zf.read(name))
    marker.write_text(f"stairway_plot\tv{VERSION}\t{SHA256}\n")


# ---- site frequency spectrum ------------------------------------------------------------------
def polarize(ref, alt, an, ac, ancestral) -> tuple[np.ndarray, np.ndarray, int]:
    """(AN, derived allele count) of the sites whose ancestral allele is REF or ALT
    (case ignored), and the number of sites dropped (missing or other allele)."""
    keep_an, derived_count = [], []
    for r, a, n, c, anc in zip(ref, alt, an, ac, ancestral):
        anc = anc.upper()
        if anc == r.upper():
            keep_an.append(n)
            derived_count.append(c)
        elif anc == a.upper():
            keep_an.append(n)
            derived_count.append(n - c)
    return np.asarray(keep_an, dtype="i8"), np.asarray(derived_count, dtype="i8"), len(ref) - len(keep_an)


def choose_projection(an, fraction: float = KEEP_FRACTION) -> int:
    """The largest n such that at least `fraction` of the sites have n or more
    called chromosomes."""
    ordered = sorted(an, reverse=True)
    k = math.ceil(fraction * len(ordered) - 1e-9)
    return int(ordered[max(k, 1) - 1])


def project(an, count, n: int) -> np.ndarray:
    """Expected SFS (bins 0..n) after projecting each site, `count` copies of the
    allele among `an` chromosomes, to n chromosomes (hypergeometric); sites with
    an < n are dropped."""
    an, count = np.asarray(an, dtype="i8"), np.asarray(count, dtype="i8")
    keep = an >= n
    out = np.zeros(n + 1)
    if not keep.any():
        return out
    pairs, counts = np.unique(np.column_stack([an[keep], count[keep]]), axis=0, return_counts=True)
    logfact = np.concatenate([[0.0], np.cumsum(np.log(np.arange(1, int(pairs[:, 0].max()) + 1)))])

    def logcomb(a, b):
        return logfact[a] - logfact[b] - logfact[a - b]

    k = np.arange(n + 1)
    for (total, hits), c in zip(pairs, counts):
        ok = (k <= hits) & (n - k <= total - hits)
        kk = k[ok]
        out[kk] += c * np.exp(logcomb(hits, kk) + logcomb(total - hits, n - kk) - logcomb(total, n))
    return out


def fold(bins, n: int) -> list:
    """Folded SFS (bins 1..n//2) from the unfolded bins 1..n-1."""
    return [bins[k - 1] + bins[n - k - 1] if k != n - k else bins[k - 1] for k in range(1, n // 2 + 1)]


def default_nrand(n: int) -> list[int]:
    """Numbers of breakpoints at the quartiles of nseq-1 (Stairway's suggestion)."""
    return [k * (n - 1) // QUARTILES for k in range(1, QUARTILES + 1)]


def n_breakpoint_sets(cfg: dict) -> int:
    """How many numbers of breakpoints are tried (known before the SFS is)."""
    nr = ANALYSIS.settings(cfg)["nrand"]
    return len(nr) if nr else QUARTILES


def nrand(cfg: dict, n: int) -> list[int]:
    return ANALYSIS.settings(cfg)["nrand"] or default_nrand(n)


def breakpoints(k: int, n: int) -> int:
    """Breakpoints Stairway actually uses for `k` (nrand): its training class caps
    them at n-2, so nrand n-1 (the last default quartile) uses n-2."""
    return min(k, n - 2)


class Site(NamedTuple):
    pos: int
    ref: str
    alt: str
    an: int
    ac: int
    ancestral: str


def parse_sites(text: str, source: Path) -> list[Site]:
    """Sites from `bcftools query` lines (POS REF ALT AN AC [ancestral])."""
    sites = []
    for line in text.splitlines():
        f = line.split("\t")
        if not (f[3].isdigit() and f[4].isdigit()):
            raise SystemExit(f"stairway_plot: {source}: site {f[0]} has no AN/AC (got AN={f[3]!r}, AC={f[4]!r}); "
                             f"the group stage should carry them")
        sites.append(Site(int(f[0]), f[1], f[2], int(f[3]), int(f[4]), f[5] if len(f) > 5 else ""))
    return sites


def read_sites(bcf: Path, field: str | None) -> list[Site]:
    fmt = "%POS\t%REF\t%ALT\t%AN\t%AC" + (f"\t%INFO/{field}" if field else "") + "\n"
    proc = subprocess.run(["bcftools", "query", "-f", fmt, str(bcf)], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise SystemExit(f"stairway_plot: bcftools query failed on {bcf}: {proc.stderr.strip()}")
    return parse_sites(proc.stdout, bcf)


def spectrum(cfg: dict, group: str, bcfs: dict[str, Path], masks: dict[str, Path | None], out: Path) -> None:
    """The group's projected SFS, n, the site counts and L (one row per bin)."""
    s = ANALYSIS.settings(cfg)
    field = cfg["input"]["vcf"].get("ancestral")
    regions = ANALYSIS.regions(cfg)
    lengths = chromosome_lengths(cfg)
    length, rows = 0, []
    for chrom, bcf in bcfs.items():
        size = lengths[chrom]
        callable_ = load_bool_array(masks[chrom], size, chrom) if masks.get(chrom) else np.ones(size, dtype=bool)
        if regions is not None:
            callable_ &= in_regions(np.arange(1, size + 1), chrom, regions)
        length += int(callable_.sum())
        sites = read_sites(bcf, field)
        pos = np.asarray([r.pos for r in sites], dtype="i8")
        inside = in_regions(pos, chrom, regions) & callable_[pos - 1] if len(pos) else np.zeros(0, dtype=bool)
        rows += [r for r, k in zip(sites, inside) if k]
    if not rows:
        raise SystemExit(f"stairway_plot: {group}: no polymorphic site")
    an = np.asarray([r.an for r in rows], dtype="i8")
    ac = np.asarray([r.ac for r in rows], dtype="i8")
    if field:
        an, count, dropped = polarize([r.ref for r in rows], [r.alt for r in rows], an, ac,
                                      [r.ancestral for r in rows])
        if not len(an):
            raise SystemExit(f"stairway_plot: {group}: no site has a usable ancestral allele "
                             f"(INFO/{field}, input.vcf.ancestral)")
    else:
        count, dropped = ac, 0
    n = s["projection"] or choose_projection(an)
    if n > an.max():
        raise SystemExit(f"stairway_plot: {group}: params.stairway_plot.projection is {n}, but no site has "
                         f"more than {an.max()} called chromosomes")
    if n < MIN_PROJECTION:
        raise SystemExit(f"stairway_plot: {group}: projected sample size {n} is under {MIN_PROJECTION}; raise "
                         f"min_group_size or set params.stairway_plot.projection")
    bins = list(project(an, count, n)[1:n])
    if not field:
        bins = fold(bins, n)
    common = {"group": group, "n": n, "folded": not field, "polymorphic_sites": len(rows),
              "retained_sites": int((an >= n).sum()), "dropped_ancestral": dropped, "callable_length": length}
    write_tsv(out, SPECTRUM_COLUMNS, [{**common, "bin": k, "sites": v} for k, v in enumerate(bins, start=1)])


def read_spectrum(path: Path) -> dict:
    rows = read_tsv(path)
    first = rows[0]
    return {"group": first["group"], "n": int(first["n"]), "folded": first["folded"] == "True",
            "sites": [float(r["sites"]) for r in rows], "L": int(first["callable_length"])}


def bins_used(cfg: dict, sp: dict) -> tuple[int, int]:
    s = ANALYSIS.settings(cfg)
    largest = len(sp["sites"])
    hi = s["largest_bin"] or largest
    if hi > largest:
        raise SystemExit(f"stairway_plot: {sp['group']}: params.stairway_plot.largest_bin is {hi}, but the "
                         f"spectrum has {largest} bins")
    return s["smallest_bin"], hi


# ---- training ---------------------------------------------------------------------------------
def run_dir(rundir: Path, group: str, q: int, i: int) -> Path:
    """One training call: the q-th number of breakpoints, the i-th input."""
    return Path(rundir) / group / f"q{q}" / f"i{i}"


def train_seed(cfg: dict, group: str, q: int, i: int) -> int:
    return derive_seed(global_seed(cfg), "stairway", group, q, i)


def _classpath(install_dir: Path, *jars: str) -> str:
    return os.pathsep.join([str(install_dir), *(str(install_dir / j) for j in jars)])


def train(cfg: dict, install_dir: Path, spectrum_tsv: Path, group: str, q: int, i: int, outdir: Path,
          last_attempt: bool) -> int:
    """One seeded training call. A call that fails on its last attempt is recorded
    as failed; before that it fails, so Snakemake retries it."""
    s = ANALYSIS.settings(cfg)
    sp = read_spectrum(spectrum_tsv)
    k = nrand(cfg, sp["n"])[q - 1]
    lo, hi = bins_used(cfg, sp)
    outdir.mkdir(parents=True, exist_ok=True)
    for old in outdir.glob("*.addTheta"):
        old.unlink()
    infile = outdir / f"{group}-{i}"
    infile.write_text(f"{group}\t{sp['n']}\t{float(sp['L'])}\t{lo}\t{hi}\n"
                      + "".join(f"\t{v!r}" for v in sp["sites"]) + "\n")
    status = {"group": group, "q": q, "input": i, "nrand": k, "seed": train_seed(cfg, group, q, i)}
    program = "Stairway_fold_training_testing8" if sp["folded"] else "Stairway_unfold_training_testing8"
    cmd = ["java", "-Xmx1g", "-cp", _classpath(install_dir, JARS[0]), program, str(infile), str(k),
           str(s["pct_training"]), str(status["seed"]), str(s["theta_upper_bound"]), str(s["dimension_factor"])]
    proc = subprocess.run(cmd, cwd=outdir, capture_output=True, text=True, check=False)
    (outdir / "stairway.log").write_text(proc.stdout + proc.stderr)
    found = list(outdir.glob("*.addTheta"))
    ok = proc.returncode == 0 and len(found) == 1 and "final model:" in found[0].read_text()
    if not ok and not last_attempt:
        print(proc.stdout[-2000:] + proc.stderr, file=sys.stderr)
        return 1
    (outdir / "status.json").write_text(json.dumps({**status, "status": "ok" if ok else "failed"}, indent=1) + "\n")
    return 0


# ---- gather -----------------------------------------------------------------------------------
def _blueprint(cfg: dict, sp: dict, ks: list[int], workdir: Path, install_dir: Path) -> Path:
    s = ANALYSIS.settings(cfg)
    lo, hi = bins_used(cfg, sp)
    lines = {"popid": sp["group"], "nseq": sp["n"], "L": float(sp["L"]),
             "whether_folded": "true" if sp["folded"] else "false",
             "SFS": " ".join(repr(v) for v in sp["sites"]), "smallest_size_of_SFS_bin_used_for_estimation": lo,
             "largest_size_of_SFS_bin_used_for_estimation": hi, "pct_training": s["pct_training"],
             "nrand": " ".join(map(str, ks)), "project_dir": workdir, "stairway_plot_dir": install_dir,
             "ninput": s["ninput"], "mu": cfg["species"]["mutation_rate"],
             "year_per_generation": cfg["species"]["generation_time"], "plot_title": sp["group"],
             "xrange": "0,0", "yrange": "0,0", "xspacing": 2, "yspacing": 2, "fontsize": 12}
    path = workdir / "stairway.blueprint"
    path.write_text("".join(f"{k}: {v}\n" for k, v in lines.items()))
    return path


def _java(args: list[str], cwd: Path, what: str) -> str:
    proc = subprocess.run(["java", "-Djava.awt.headless=true", *args], cwd=cwd, capture_output=True, text=True,
                          check=False)
    (cwd / f"{what}.log").write_text(proc.stdout + proc.stderr)
    if proc.returncode != 0:
        raise SystemExit(f"stairway_plot: {what} failed (see {cwd / (what + '.log')}): {proc.stderr[-1000:]}")
    return proc.stdout


def gather(cfg: dict, group: str, spectrum_tsv: Path, rundir: Path, install_dir: Path, workdir: Path,
           out_summary: Path, out_training: Path) -> None:
    """Stairpainter's choice of the number of breakpoints over the successful
    training calls, then Stairway's summary of the chosen calls (median and 2.5%,
    97.5% percentiles of Ne through time)."""
    s = ANALYSIS.settings(cfg)
    calls = {(q, i): run_dir(rundir, group, q, i) for q in range(1, n_breakpoint_sets(cfg) + 1)
             for i in range(1, s["ninput"] + 1)}
    ok = [key for key, d in calls.items() if json.loads((d / "status.json").read_text())["status"] == "ok"]
    if len(ok) < s["min_success_fraction"] * len(calls):
        raise SystemExit(f"stairway_plot: {group}: only {len(ok)} of {len(calls)} training runs succeeded, fewer "
                         f"than params.stairway_plot.min_success_fraction ({s['min_success_fraction']}); see "
                         f"the run logs in {Path(rundir) / group}")
    sp = read_spectrum(spectrum_tsv)
    ks = nrand(cfg, sp["n"])
    for q, k in enumerate(ks, start=1):
        if not any(key[0] == q for key in ok):
            raise SystemExit(f"stairway_plot: {group}: no training run with {k} breakpoints succeeded")
    if workdir.exists():
        shutil.rmtree(workdir)
    for q, i in ok:
        dest = workdir / f"rand{ks[q - 1]}"
        dest.mkdir(parents=True, exist_ok=True)
        for f in calls[(q, i)].glob("*.addTheta"):
            shutil.copy(f, dest / f.name)
    blueprint = _blueprint(cfg, sp, ks, workdir, install_dir)
    _java(["-Xmx1g", "-cp", str(install_dir), "Stairpainter", blueprint.name], workdir, "stairpainter")
    plan_file = workdir / f"{blueprint.name}.plot.sh"
    plan = plan_file.read_text()
    picked = re.search(r"^(?:cp |COPY).*?rand(\d+)[/\\]", plan, re.MULTILINE)
    if not picked:
        raise SystemExit(f"stairway_plot: {group}: Stairpainter chose no number of breakpoints "
                         f"(no copy line in {plan_file}; see {workdir / 'stairpainter.log'})")
    chosen = int(picked.group(1))
    (workdir / "final").mkdir(exist_ok=True)  # Stairpainter creates it
    for f in (workdir / f"rand{chosen}").glob("*.addTheta"):
        shutil.copy(f, workdir / "final" / f.name)
    _java(["-Xmx4g", "-cp", _classpath(install_dir, *JARS[1:]), "Stairway_output_summary_plot2", blueprint.name],
          workdir, "summary")
    mu = cfg["species"]["mutation_rate"]
    rows = read_tsv(workdir / f"{group}.final.summary")
    write_tsv(out_summary, SUMMARY_COLUMNS, [
        {"generation": float(r["mutation_per_site"]) / mu, "year": float(r["year"]), "ne": float(r["Ne_median"]),
         "ne_low": float(r["Ne_2.5%"]), "ne_high": float(r["Ne_97.5%"])} for r in rows])
    loglik = {int(m.group(1)): (float(m.group(2)), float(m.group(3))) for m in
              re.finditer(r"rand(\d+): average logLikelihood=(\S+) median logLikelihood=(\S+)", plan)}
    write_tsv(out_training, TRAINING_COLUMNS, [
        {"nrand": k, "breakpoints": breakpoints(k, sp["n"]), "runs": s["ninput"],
         "succeeded": sum(1 for key in ok if key[0] == q),
         "average_loglik": loglik[k][0], "median_loglik": loglik[k][1], "chosen": k == chosen}
        for q, k in enumerate(ks, start=1)])


# ---- CLI --------------------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    i = sub.add_parser("install")
    i.add_argument("--archive", default="")
    i.add_argument("--dir", required=True, type=Path)
    i.add_argument("--marker", required=True, type=Path)
    c = sub.add_parser("spectrum")
    c.add_argument("--config-json", required=True)
    c.add_argument("--group", required=True)
    c.add_argument("--chroms", nargs="+", required=True)
    c.add_argument("--bcfs", nargs="+", required=True, type=Path)
    c.add_argument("--masks", nargs="*", default=[], type=Path)
    c.add_argument("--out", required=True, type=Path)
    t = sub.add_parser("train")
    t.add_argument("--config-json", required=True)
    t.add_argument("--install", required=True, type=Path)
    t.add_argument("--spectrum", required=True, type=Path)
    t.add_argument("--group", required=True)
    t.add_argument("--q", required=True, type=int)
    t.add_argument("--input", required=True, type=int)
    t.add_argument("--outdir", required=True, type=Path)
    t.add_argument("--attempt", required=True, type=int)
    t.add_argument("--max-attempts", required=True, type=int)
    g = sub.add_parser("gather")
    g.add_argument("--config-json", required=True)
    g.add_argument("--group", required=True)
    g.add_argument("--spectrum", required=True, type=Path)
    g.add_argument("--rundir", required=True, type=Path)
    g.add_argument("--install", required=True, type=Path)
    g.add_argument("--workdir", required=True, type=Path)
    g.add_argument("--summary", required=True, type=Path)
    g.add_argument("--training", required=True, type=Path)
    p = sub.add_parser("plot")
    p.add_argument("--config-json", required=True)
    p.add_argument("--groups", nargs="+", required=True)
    p.add_argument("--summaries", nargs="+", required=True, type=Path)
    p.add_argument("--spectra", nargs="+", required=True, type=Path)
    p.add_argument("--colors", required=True, type=Path)
    p.add_argument("--figdir", required=True, type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "install":
        install(a.archive or None, a.dir, a.marker)
        return 0
    cfg = json.loads(a.config_json)
    if a.cmd == "spectrum":
        masks = dict(zip(a.chroms, a.masks)) if a.masks else {}
        spectrum(cfg, a.group, dict(zip(a.chroms, a.bcfs)), masks, a.out)
    elif a.cmd == "train":
        return train(cfg, a.install, a.spectrum, a.group, a.q, a.input, a.outdir, a.attempt >= a.max_attempts)
    elif a.cmd == "gather":
        gather(cfg, a.group, a.spectrum, a.rundir, a.install, a.workdir, a.summary, a.training)
    else:
        from .plots.stairway import plot
        plot(cfg, dict(zip(a.groups, a.summaries)), dict(zip(a.groups, a.spectra)), a.colors, a.figdir)
    return 0
