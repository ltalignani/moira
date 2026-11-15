"""Optional module `pong` (enabled in `analyses` with admixture): align the ADMIXTURE runs across replicates and K with
pong (run headless by the workflow, in its own environment), then read its alignment back to
colour each K's best replicate consistently across K.

pong's verbose output holds two text tables, each after a "====" rule:
- best_alignment_across_K.txt (only with more than one K): one row per K, the
  major mode run of that K, then K_max slots; slot j holds that run's Q column
  shown in colour j (a column repeated over several slots is a cluster that
  splits at a larger K);
- best_alignment_per_K.txt: under "K=k" headings, one row per run, the run then
  its Q column matched to each Q column of the major mode run (first row).
"""
from __future__ import annotations

import re
from pathlib import Path

from .admixture import ANALYSIS, native_q, parse_source, run_dir, source_label
from .figures import read_colors
from .mask import read_samples
from .tables import read_tsv, write_tsv

ACROSS = "best_alignment_across_K.txt"
PER_K = "best_alignment_per_K.txt"


def run_id(subset, k, replicate) -> str:
    """pong's name for a run."""
    return f"K{k}_{source_label(subset, replicate)}"


def _run_row(line: str) -> tuple[str, list[int]]:
    """A data row: run name, then integers; pong marks representative runs with a final "*"."""
    name, *cols = line.removesuffix("\t*").split("\t")
    return name, [int(c) for c in cols]


def _across(path: Path) -> dict[str, list[int]]:
    """Only data rows contain tabs (pong's banner and headings do not)."""
    return dict(_run_row(line) for line in path.read_text().splitlines() if "\t" in line)


def _per_k(path: Path) -> dict[int, list[tuple[str, list[int]]]]:
    out: dict[int, list[tuple[str, list[int]]]] = {}
    k = None
    for line in path.read_text().splitlines():
        m = re.match(r"_+ K=(\d+)", line)
        if m:
            k = int(m.group(1))
            out[k] = []
        elif k is not None and "\t" in line:
            out[k].append(_run_row(line))
    return out


def cluster_slots(pong_dir: Path, runs_by_k: dict[int, str]) -> dict[int, dict[int, int]]:
    """For each K, the colour slot (1-based) of each Q column of the named run:
    the first slot of the major mode cluster it matches."""
    per_k = _per_k(pong_dir / PER_K)
    across_path = pong_dir / ACROSS
    across = _across(across_path) if across_path.exists() else {}
    out = {}
    for k, name in runs_by_k.items():
        primary, _ = per_k[k][0]
        rel = dict(per_k[k])[name]
        slots = across.get(primary, list(range(1, k + 1)))
        first_slot = {c: slots.index(c) + 1 for c in range(1, k + 1)}
        out[k] = {rel[c - 1]: first_slot[c] for c in range(1, k + 1)}
    return out


# ---- workflow steps ---------------------------------------------------------------------------
def prepare(cv_tsv: Path, rundir: Path, samples_tsv: Path, colors_tsv: Path, outdir: Path) -> None:
    """pong's inputs: the file map of every successful run, each sample's group
    (in the Q row order, i.e. the .fam order) and the group order and labels."""
    outdir.mkdir(parents=True, exist_ok=True)
    ok = [r for r in read_tsv(cv_tsv) if r["status"] == "ok"]
    if not ok:
        raise SystemExit(f"pong: no successful ADMIXTURE run to align (see {cv_tsv})")
    with open(outdir / "filemap.txt", "w") as fh:
        for r in sorted(ok, key=lambda r: (int(r["K"]), int(r["subset"]), int(r["replicate"]))):
            q = native_q(rundir, r["subset"], r["K"], r["replicate"])
            fh.write(f"{run_id(r['subset'], r['K'], r['replicate'])}\t{r['K']}\t{q.resolve()}\n")
    first = ok[0]
    qtsv = run_dir(rundir, first["subset"], first["K"], first["replicate"]) / "run.Q.tsv"
    group_of = {c: g for _v, c, g in read_samples(samples_tsv)}
    codes = [r["code"] for r in read_tsv(qtsv)]
    (outdir / "ind2pop.txt").write_text("".join(f"{group_of[c]}\n" for c in codes))
    colors = read_colors(colors_tsv)
    present = {group_of[c] for c in codes}
    (outdir / "pop_names.txt").write_text(
        "".join(f"{g}\t{v['label']}\n" for g, v in colors.items() if g in present))


def alignment_table(cfg: dict, adm_dir: Path, pong_dir: Path, out: Path) -> None:
    """Colour slot of each Q column of each K's best replicate (Moira's Q tables)."""
    s = ANALYSIS.settings(cfg)
    best = {}
    for k in range(s["k_min"], s["k_max"] + 1):
        q = read_tsv(adm_dir / f"admixture_Q_K{k}.tsv")
        if q:
            subset, replicate = parse_source(q[0]["source"])
            best[k] = run_id(subset, k, replicate)
    slots = cluster_slots(pong_dir, best)
    write_tsv(out, ["K", "run", "cluster", "slot"],
              [{"K": k, "run": best[k], "cluster": f"Q{c}", "slot": slot}
               for k in sorted(slots) for c, slot in sorted(slots[k].items())])
