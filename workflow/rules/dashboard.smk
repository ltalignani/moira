# Results dashboard: one self-contained offline HTML page per dataset, built from
# the sections the enabled analyses declared (dashboard_entry) and the run's
# overview. Optional sources (validation report, ...) appear only when present.
import hashlib
import subprocess

from moira.analyses import ANALYSES as _ANALYSES, IMPLEMENTED as _IMPLEMENTED
from moira.resources import attempt_mem

DASHBOARD_HTML = RESULTS / "dashboard.html"
# the callable-mask summary is shown only when an enabled analysis builds the mask
DASHBOARD_MASKS = any(_ANALYSES[a].get("mask_scope") and use_mask(config, a)
                      for a in config["analyses"] if a in _IMPLEMENTED)
DASHBOARD_ENVS = sorted((Path(workflow.basedir) / "envs").glob("*.yaml"))
# Optional sources, shown when their file exists. They are never required; one
# that exists when the workflow starts is an input, so the page is rebuilt when
# it appears or changes. The AI drafts (rules/ai.smk) are of kind AI_DRAFT, with their
# provenance file. The benchmark summary is written at the end of a run, so the page
# shows the previous runs' (rebuilt when the summary changes).
DASHBOARD_OPTIONAL = [{"id": "validation", "title": "Validation report", "table": str(VAL_DIR / "report.tsv")},
                      *AI_DASHBOARD,
                      {"id": "benchmarks", "title": "Benchmark summary", "table": str(BENCH_SUMMARY)}]


def moira_commit():
    """Commit of the workflow code, "+ local changes" when the tree is not clean."""
    git = ["git", "-C", workflow.basedir]
    try:
        head = subprocess.run([*git, "rev-parse", "--short=12", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()
        dirty = subprocess.run([*git, "status", "--porcelain", "--untracked-files=no"], capture_output=True,
                               text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown (not a git checkout)"
    return head + (" + local changes" if dirty else "")


def dashboard_spec():
    return json.dumps({
        "dataset": config["dataset"]["name"],
        "seed": config["seed"],
        "commit": moira_commit(),
        "config_digest": hashlib.sha256(json.dumps(config, sort_keys=True, default=str).encode()).hexdigest()[:16],
        "reference": config["input"]["reference"],
        "chromosomes": CHROMS,
        "groups": list(GROUPS),
        "haplotype_source": moira_haplotypes.SOURCE_LABELS[HAPLOTYPE_SOURCE],
        "mask_dir": str(MASK_DIR) if DASHBOARD_MASKS else None,
        "entries": DASHBOARD,
        "optional": DASHBOARD_OPTIONAL,
        "warnings": RUN_WARNINGS,
        "divergences": str(DIVERGENCES_REGISTER),
    }, sort_keys=True)


if config["dashboard"]:
    TARGETS.append(DASHBOARD_HTML)


rule dashboard:
    input:
        report=CHECK_DIR / "report.json",
        colors=FIG_DIR / "colors.tsv",
        masks=expand(MASK_DIR / "{sub}" / "{chrom}.callable.bed.gz",
                     sub=["global"] + [f"groups/{g}" for g in GROUPS], chrom=CHROMS) if DASHBOARD_MASKS else [],
        envs=DASHBOARD_ENVS,
        figures=[f for e in DASHBOARD for f in e["figures"]],
        tables=[t for e in DASHBOARD for t in e["tables"]],
        optional=[f for s in DASHBOARD_OPTIONAL if Path(s["table"]).is_file()
                  for f in (s["table"], s.get("provenance")) if f],
    output:
        DASHBOARD_HTML,
    params:
        # evaluated once the whole workflow is read, so warnings emitted after this file count
        spec=lambda wildcards: dashboard_spec(),
        script=Path(workflow.basedir) / "scripts" / "dashboard.py",
    log:
        RESULTS / "logs" / "dashboard.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "dashboard.tsv"
    shell:
        "python {params.script:q} --spec-json {params.spec:q} --report {input.report:q} "
        "--colors {input.colors:q} --envs {input.envs:q} --out {output:q} 2> {log:q}"
