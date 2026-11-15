# Demography: GONE2 (independent-runs mode) and its robustness statistic G.
from moira import gone2 as moira_gone2

GONE2_DIR = RESULTS / "demography" / "gone2"
GONE2_ROBUSTNESS = GONE2_DIR / "gone2_robustness.tsv"
GONE2_WORK = SCRATCH / "gone2"
GONE2_SCRIPT = Path(workflow.basedir) / "scripts" / "demography_gone2.py"
_gone2 = moira_gone2.ANALYSIS.settings(config)
GONE2_MASKING = "masked" if use_mask(config, "gone2") else "unmasked"
# each run is retried (memory grows per attempt); a run that still fails on its last
# attempt is recorded as failed instead of stopping the gather step
GONE2_RETRIES = _gone2["retries"]
GONE2_GROUPS, GONE2_CHROMS, GONE2_FIGURES, GONE2_G_FIGURES = [], [], [], []

if enable_analysis("gone2", moira_gone2):
    _policy = moira_groups.group_policy("gone2", GROUPS, config["min_group_size"])
    GONE2_GROUPS = [g for g in GROUPS if _policy[g] != "skip"]
    GONE2_CHROMS = moira_gone2.ANALYSIS.chromosomes(config)
    if GONE2_MASKING != "masked":
        warn("gone2: no callable mask (params.gone2.use_mask is false)")
    if GONE2_GROUPS:
        GONE2_FIGURES = figure_files(GONE2_DIR / "figures", [*(f"gone2_{g}" for g in GONE2_GROUPS), "gone2_overlay"])
        GONE2_G_FIGURES = figure_files(GONE2_DIR / "figures", [f"gone2_robustness_{g}" for g in GONE2_GROUPS])
        TARGETS += [*(GONE2_DIR / f"{g}.summary.tsv" for g in GONE2_GROUPS), *GONE2_FIGURES,
                    GONE2_ROBUSTNESS, *GONE2_G_FIGURES]
    else:
        warn("gone2: no group reaches the minimum group size; no GONE2 run")
    dashboard_entry("gone2", "GONE2 (Ne from linkage disequilibrium, independent runs)",
                    [*GONE2_FIGURES, *GONE2_G_FIGURES],
                    [*(GONE2_DIR / f"{g}.{t}.tsv" for g in GONE2_GROUPS for t in ("summary", "replicates", "chromosomes")),
                     *([GONE2_ROBUSTNESS] if GONE2_GROUPS else [])],
                    _gone2, ["gone2-vs-gone1", "generation-labels", "derived-seeds", "gone2-g-generation-mapping"])


rule demography_gone2_prepare:
    input:
        bcf=lambda wc: [STAGES / "group" / wc.group / GONE2_MASKING / "biallelic" / f"{c}.bcf" for c in GONE2_CHROMS],
        csi=lambda wc: [STAGES / "group" / wc.group / GONE2_MASKING / "biallelic" / f"{c}.bcf.csi" for c in GONE2_CHROMS],
    output:
        vcf=GONE2_WORK / "{group}" / "input.vcf",
        chroms=GONE2_DIR / "{group}.chromosomes.tsv",
    params:
        cfg=cfg_json("params", "regions", "species", analysis="gone2"),
        script=GONE2_SCRIPT,
    log:
        RESULTS / "logs" / "demography_gone2_prepare" / "{group}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "demography_gone2_prepare" / "{group}.tsv"
    shell:
        "python {params.script:q} prepare --config-json {params.cfg:q} --group {wildcards.group} "
        "--bcfs {input.bcf:q} --vcf {output.vcf:q} --chromosomes {output.chroms:q} 2>&1 | tee {log:q}"


rule demography_gone2_run:
    input:
        GONE2_WORK / "{group}" / "input.vcf",
    output:
        GONE2_DIR / "runs" / "{group}" / "r{run}" / "status.json",  # layout: moira.gone2.run_dir
    params:
        cfg=cfg_json("params", "species", "seed", analysis="gone2"),
        script=GONE2_SCRIPT,
        binary=(config.get("tools") or {}).get("gone2", ""),
        outdir=lambda wc: moira_gone2.run_dir(GONE2_DIR / "runs", wc.group, wc.run),
        max_attempts=GONE2_RETRIES + 1,
    wildcard_constraints:
        run=r"\d+",
    log:
        RESULTS / "logs" / "demography_gone2_run" / "{group}_r{run}.log",
    retries: GONE2_RETRIES
    conda:
        "../envs/python-popgen.yaml"
    threads: _gone2["threads"]
    resources:
        mem_mb=attempt_mem(4000),
        attempt=lambda wc, attempt: attempt,
    benchmark:
        RESULTS / "benchmarks" / "demography_gone2_run" / "{group}_r{run}.tsv"
    shell:
        "python {params.script:q} run --config-json {params.cfg:q} --binary {params.binary:q} "
        "--vcf {input:q} --group {wildcards.group} --run {wildcards.run} --threads {threads} "
        "--outdir {params.outdir:q} --attempt {resources.attempt} --max-attempts {params.max_attempts} 2> {log:q}"


rule demography_gone2_gather:
    input:
        lambda wc: [moira_gone2.run_dir(GONE2_DIR / "runs", wc.group, i) / "status.json"
                    for i in moira_gone2.run_numbers(config)],
    output:
        replicates=GONE2_DIR / "{group}.replicates.tsv",
        summary=GONE2_DIR / "{group}.summary.tsv",
    params:
        cfg=cfg_json("params", "species", analysis="gone2"),
        script=GONE2_SCRIPT,
        rundir=GONE2_DIR / "runs",
    log:
        RESULTS / "logs" / "demography_gone2_gather" / "{group}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "demography_gone2_gather" / "{group}.tsv"
    shell:
        "python {params.script:q} gather --config-json {params.cfg:q} --group {wildcards.group} "
        "--rundir {params.rundir:q} --replicates {output.replicates:q} --summary {output.summary:q} "
        "2>&1 | tee {log:q}"


rule demography_gone2_figures:
    input:
        summaries=[GONE2_DIR / f"{g}.summary.tsv" for g in GONE2_GROUPS],
        colors=FIG_DIR / "colors.tsv",
    output:
        GONE2_FIGURES,
    params:
        cfg=cfg_json("figures"),
        script=GONE2_SCRIPT,
        groups=GONE2_GROUPS,
        figdir=GONE2_DIR / "figures",
    log:
        RESULTS / "logs" / "demography_gone2_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "demography_gone2_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --summaries {input.summaries:q} "
        "--groups {params.groups} --colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"


# robustness statistic G = n·sqrt(theta)/Ne per generation (moira.gone2.run_g), on the
# successful independent runs; no validation reference (BLAG GONE2 robustness notebooks).
# The summaries are inputs so that gather's min_success_fraction check gates G too.
rule demography_gone2_robustness:
    input:
        runs=[moira_gone2.run_dir(GONE2_DIR / "runs", g, i) / "status.json"
              for g in GONE2_GROUPS for i in moira_gone2.run_numbers(config)],
        summaries=[GONE2_DIR / f"{g}.summary.tsv" for g in GONE2_GROUPS],
    output:
        GONE2_ROBUSTNESS,
    params:
        cfg=cfg_json("params", "species", analysis="gone2"),
        script=GONE2_SCRIPT,
        groups=GONE2_GROUPS,
        rundir=GONE2_DIR / "runs",
    log:
        RESULTS / "logs" / "demography_gone2_robustness.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "demography_gone2_robustness.tsv"
    shell:
        "python {params.script:q} robustness --config-json {params.cfg:q} --groups {params.groups} "
        "--rundir {params.rundir:q} --out {output:q} 2> {log:q}"


rule demography_gone2_robustness_figures:
    input:
        table=GONE2_ROBUSTNESS,
        summaries=[GONE2_DIR / f"{g}.summary.tsv" for g in GONE2_GROUPS],
        colors=FIG_DIR / "colors.tsv",
    output:
        GONE2_G_FIGURES,
    params:
        cfg=cfg_json("params", "figures", analysis="gone2"),
        script=GONE2_SCRIPT,
        groups=GONE2_GROUPS,
        figdir=GONE2_DIR / "figures",
    log:
        RESULTS / "logs" / "demography_gone2_robustness_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "demography_gone2_robustness_figures.tsv"
    shell:
        "python {params.script:q} plot-robustness --config-json {params.cfg:q} --table {input.table:q} "
        "--summaries {input.summaries:q} --groups {params.groups} --colors {input.colors:q} "
        "--figdir {params.figdir:q} 2> {log:q}"
