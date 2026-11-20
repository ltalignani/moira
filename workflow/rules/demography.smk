# Demography: GONE2 (block bootstrap or independent runs) and its robustness statistic G;
# Stairway Plot 2 (Ne from the site frequency spectrum); panmixia test between group pairs.
import shlex

from moira import gone2 as moira_gone2
from moira import panmixia as moira_panmixia
from moira import stairway as moira_stairway
from moira.resources import attempt_mem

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
# the effective uncertainty mode: the block bootstrap falls back to independent runs
# below moira.gone2.MIN_BLOCKS blocks (tiled from the reference lengths, so known here)
GONE2_MODE = _gone2["uncertainty"]
GONE2_BOOTSTRAP = False

if enable_analysis("gone2", moira_gone2):
    _policy = moira_groups.group_policy("gone2", GROUPS, config["min_group_size"])
    GONE2_GROUPS = [g for g in GROUPS if _policy[g] != "skip"]
    GONE2_CHROMS = moira_gone2.ANALYSIS.chromosomes(config)
    from moira.inputcheck import chromosome_lengths
    GONE2_MODE, _, _fallback = moira_gone2.plan(config, chromosome_lengths(config))
    GONE2_BOOTSTRAP = GONE2_MODE == "bootstrap"
    if _fallback:
        warn(_fallback)
    if GONE2_MASKING != "masked":
        warn("gone2: no callable mask (params.gone2.use_mask is false)")
    GONE2_TABLES = ["summary", "runs", *(["bootstrap", "blocks"] if GONE2_BOOTSTRAP else []), "chromosomes"]
    if GONE2_GROUPS:
        GONE2_FIGURES = figure_files(GONE2_DIR / "figures", [*(f"gone2_{g}" for g in GONE2_GROUPS), "gone2_overlay"])
        GONE2_G_FIGURES = figure_files(GONE2_DIR / "figures", [f"gone2_robustness_{g}" for g in GONE2_GROUPS])
        TARGETS += [*(GONE2_DIR / f"{g}.summary.tsv" for g in GONE2_GROUPS), *GONE2_FIGURES,
                    GONE2_ROBUSTNESS, *GONE2_G_FIGURES]
    else:
        warn("gone2: no group reaches the minimum group size; no GONE2 run")
    dashboard_entry("gone2", "GONE2 (Ne from linkage disequilibrium, independent runs)",
                    [*GONE2_FIGURES, *GONE2_G_FIGURES],
                    [*(GONE2_DIR / f"{g}.{t}.tsv" for g in GONE2_GROUPS for t in GONE2_TABLES),
                     *([GONE2_ROBUSTNESS] if GONE2_GROUPS else [])],
                    {**_gone2, "uncertainty": GONE2_MODE},
                    ["gone2-vs-gone1", "generation-labels", "derived-seeds", "gone2-g-generation-mapping",
                     *(["gone2-block-size"] if GONE2_BOOTSTRAP else [])])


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


# a bootstrap replicate: the group's blocks drawn with replacement, renumbered as
# distinct chromosomes, one seeded GONE2 run (moira.gone2.bootstrap)
rule demography_gone2_blocks:
    input:
        GONE2_WORK / "{group}" / "input.vcf",
    output:
        GONE2_DIR / "{group}.blocks.tsv",
    params:
        cfg=cfg_json("params", "regions", "species", "input", "genome", analysis="gone2"),
        script=GONE2_SCRIPT,
    log:
        RESULTS / "logs" / "demography_gone2_blocks" / "{group}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "demography_gone2_blocks" / "{group}.tsv"
    shell:
        "python {params.script:q} blocks --config-json {params.cfg:q} --vcf {input:q} --out {output:q} 2> {log:q}"


rule demography_gone2_bootstrap:
    input:
        vcf=GONE2_WORK / "{group}" / "input.vcf",
        blocks=GONE2_DIR / "{group}.blocks.tsv",
    output:
        GONE2_DIR / "runs" / "{group}" / "b{replicate}" / "status.json",  # layout: moira.gone2.replicate_dir
    params:
        cfg=cfg_json("params", "species", "seed", analysis="gone2"),
        script=GONE2_SCRIPT,
        binary=(config.get("tools") or {}).get("gone2", ""),
        outdir=lambda wc: moira_gone2.replicate_dir(GONE2_DIR / "runs", wc.group, wc.replicate),
        max_attempts=GONE2_RETRIES + 1,
    wildcard_constraints:
        replicate=r"\d+",
    log:
        RESULTS / "logs" / "demography_gone2_bootstrap" / "{group}_b{replicate}.log",
    retries: GONE2_RETRIES
    conda:
        "../envs/python-popgen.yaml"
    threads: _gone2["threads"]
    resources:
        mem_mb=attempt_mem(4000),
        attempt=lambda wc, attempt: attempt,
    benchmark:
        RESULTS / "benchmarks" / "demography_gone2_bootstrap" / "{group}_b{replicate}.tsv"
    shell:
        "python {params.script:q} bootstrap --config-json {params.cfg:q} --binary {params.binary:q} "
        "--vcf {input.vcf:q} --blocks {input.blocks:q} --group {wildcards.group} --replicate {wildcards.replicate} "
        "--threads {threads} --outdir {params.outdir:q} --attempt {resources.attempt} "
        "--max-attempts {params.max_attempts} 2> {log:q}"


def gone2_run_statuses(group):
    """status.json of the group's independent runs (point_runs in the bootstrap mode)."""
    return [moira_gone2.run_dir(GONE2_DIR / "runs", group, i) / "status.json"
            for i in moira_gone2.run_numbers(config, GONE2_MODE)]


GONE2_BOOTSTRAP_OUT = [GONE2_DIR / "{group}.bootstrap.tsv"] if GONE2_BOOTSTRAP else []


rule demography_gone2_gather:
    input:
        runs=lambda wc: gone2_run_statuses(wc.group),
        replicates=lambda wc: [moira_gone2.replicate_dir(GONE2_DIR / "runs", wc.group, i) / "status.json"
                               for i in moira_gone2.replicate_numbers(config)] if GONE2_BOOTSTRAP else [],
    # positional: Snakemake has no conditional named output (the bootstrap matrix exists in bootstrap mode only)
    output:
        GONE2_DIR / "{group}.runs.tsv",
        GONE2_DIR / "{group}.summary.tsv",
        GONE2_BOOTSTRAP_OUT,
    params:
        cfg=cfg_json("params", "species", analysis="gone2"),
        script=GONE2_SCRIPT,
        rundir=GONE2_DIR / "runs",
        mode=GONE2_MODE,
        bootstrap=lambda wc, output: f"--bootstrap {shlex.quote(str(output[2]))}" if GONE2_BOOTSTRAP else "",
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
        "python {params.script:q} gather --config-json {params.cfg:q} --group {wildcards.group} --mode {params.mode} "
        "--rundir {params.rundir:q} --runs {output[0]:q} --summary {output[1]:q} {params.bootstrap} "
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
# successful independent runs, never on bootstrap replicates; no validation reference
# (BLAG GONE2 robustness notebooks).
# The summaries are inputs so that gather's min_success_fraction check gates G too.
rule demography_gone2_robustness:
    input:
        runs=[s for g in GONE2_GROUPS for s in gone2_run_statuses(g)],
        summaries=[GONE2_DIR / f"{g}.summary.tsv" for g in GONE2_GROUPS],
    output:
        GONE2_ROBUSTNESS,
    params:
        cfg=cfg_json("params", "species", analysis="gone2"),
        script=GONE2_SCRIPT,
        groups=GONE2_GROUPS,
        rundir=GONE2_DIR / "runs",
        mode=GONE2_MODE,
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
        "python {params.script:q} robustness --config-json {params.cfg:q} --mode {params.mode} --groups {params.groups} "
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


# ---- Stairway Plot 2 ----------------------------------------------------------------------------
# The SFS is Moira's (moira.stairway.spectrum); each training call (input x number of
# breakpoints) is one job; the gather step runs Stairpainter and Stairway's summary class.

STAIRWAY_DIR = RESULTS / "demography" / "stairway_plot"
STAIRWAY_SCRIPT = Path(workflow.basedir) / "scripts" / "demography_stairway.py"
_stairway = moira_stairway.ANALYSIS.settings(config)
STAIRWAY_INSTALL = moira_stairway.install_path(config, SCRATCH)
STAIRWAY_MASKED = use_mask(config, "stairway_plot")
STAIRWAY_RETRIES = _stairway["retries"]
STAIRWAY_GROUPS, STAIRWAY_CHROMS, STAIRWAY_FIGURES = [], [], []

if enable_analysis("stairway_plot", moira_stairway):
    _policy = moira_groups.group_policy("stairway_plot", GROUPS, config["min_group_size"])
    STAIRWAY_GROUPS = [g for g in GROUPS if _policy[g] != "skip"]
    STAIRWAY_CHROMS = moira_stairway.ANALYSIS.chromosomes(config)
    if not STAIRWAY_MASKED:
        warn("stairway_plot: no callable mask (params.stairway_plot.use_mask is false); "
             "L is the length of the analysed chromosomes")
    if STAIRWAY_GROUPS:
        STAIRWAY_FIGURES = figure_files(STAIRWAY_DIR / "figures", [
            *(f"stairway_plot_{g}" for g in STAIRWAY_GROUPS), "stairway_plot_overlay",
            *(f"stairway_plot_spectrum_{g}" for g in STAIRWAY_GROUPS)])
        TARGETS += [*(STAIRWAY_DIR / f"{g}.summary.tsv" for g in STAIRWAY_GROUPS), *STAIRWAY_FIGURES]
    else:
        warn("stairway_plot: no group reaches the minimum group size; no Stairway Plot run")
    dashboard_entry("stairway_plot", "Stairway Plot 2 (Ne from the site frequency spectrum)", STAIRWAY_FIGURES,
                    [STAIRWAY_DIR / f"{g}.{t}.tsv" for g in STAIRWAY_GROUPS
                     for t in ("spectrum", "summary", "training")],
                    _stairway, ["stairway-projection", "derived-seeds"])


rule demography_stairway_install:
    output:
        STAIRWAY_INSTALL / ".installed",
    params:
        script=STAIRWAY_SCRIPT,
        archive=_stairway["archive"] or "",
        dir=STAIRWAY_INSTALL,
    log:
        RESULTS / "logs" / "demography_stairway_install.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "demography_stairway_install.tsv"
    shell:
        "python {params.script:q} install --archive {params.archive:q} --dir {params.dir:q} "
        "--marker {output:q} 2> {log:q}"


def stairway_inputs(wildcards):
    masking = "masked" if STAIRWAY_MASKED else "unmasked"
    out = {"bcf": [STAGES / "group" / wildcards.group / masking / "biallelic" / f"{c}.bcf" for c in STAIRWAY_CHROMS]}
    out["mask"] = ([mask_path(config, "stairway_plot", c, wildcards.group) for c in STAIRWAY_CHROMS]
                   if STAIRWAY_MASKED else [])
    return out


rule demography_stairway_spectrum:
    input:
        unpack(stairway_inputs),
    output:
        STAIRWAY_DIR / "{group}.spectrum.tsv",
    params:
        cfg=cfg_json("params", "regions", "input", "genome", analysis="stairway_plot"),
        script=STAIRWAY_SCRIPT,
        chroms=STAIRWAY_CHROMS,
        masks=lambda wc, input: " ".join(shlex.quote(str(m)) for m in input.mask),
    log:
        RESULTS / "logs" / "demography_stairway_spectrum" / "{group}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "demography_stairway_spectrum" / "{group}.tsv"
    shell:
        "python {params.script:q} spectrum --config-json {params.cfg:q} --group {wildcards.group} "
        "--chroms {params.chroms} --bcfs {input.bcf:q} --masks {params.masks} --out {output:q} 2> {log:q}"


rule demography_stairway_train:
    input:
        spectrum=STAIRWAY_DIR / "{group}.spectrum.tsv",
        installed=STAIRWAY_INSTALL / ".installed",
    output:
        STAIRWAY_DIR / "runs" / "{group}" / "q{q}" / "i{i}" / "status.json",  # layout: moira.stairway.run_dir
    params:
        cfg=cfg_json("params", "seed", analysis="stairway_plot"),
        script=STAIRWAY_SCRIPT,
        install=STAIRWAY_INSTALL,
        outdir=lambda wc: moira_stairway.run_dir(STAIRWAY_DIR / "runs", wc.group, wc.q, wc.i),
        max_attempts=STAIRWAY_RETRIES + 1,
    wildcard_constraints:
        q=r"\d+",
        i=r"\d+",
    log:
        RESULTS / "logs" / "demography_stairway_train" / "{group}_q{q}_i{i}.log",
    retries: STAIRWAY_RETRIES
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1500),
        attempt=lambda wc, attempt: attempt,
    benchmark:
        RESULTS / "benchmarks" / "demography_stairway_train" / "{group}_q{q}_i{i}.tsv"
    shell:
        "python {params.script:q} train --config-json {params.cfg:q} --install {params.install:q} "
        "--spectrum {input.spectrum:q} --group {wildcards.group} --q {wildcards.q} --input {wildcards.i} "
        "--outdir {params.outdir:q} --attempt {resources.attempt} --max-attempts {params.max_attempts} 2> {log:q}"


rule demography_stairway_gather:
    input:
        runs=lambda wc: [moira_stairway.run_dir(STAIRWAY_DIR / "runs", wc.group, q, i) / "status.json"
                         for q in range(1, moira_stairway.n_breakpoint_sets(config) + 1)
                         for i in range(1, _stairway["ninput"] + 1)],
        spectrum=STAIRWAY_DIR / "{group}.spectrum.tsv",
        installed=STAIRWAY_INSTALL / ".installed",
    output:
        summary=STAIRWAY_DIR / "{group}.summary.tsv",
        training=STAIRWAY_DIR / "{group}.training.tsv",
    params:
        cfg=cfg_json("params", "species", analysis="stairway_plot"),
        script=STAIRWAY_SCRIPT,
        rundir=STAIRWAY_DIR / "runs",
        install=STAIRWAY_INSTALL,
        workdir=lambda wc: SCRATCH / "stairway_plot" / wc.group,
    log:
        RESULTS / "logs" / "demography_stairway_gather" / "{group}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(5000),
    benchmark:
        RESULTS / "benchmarks" / "demography_stairway_gather" / "{group}.tsv"
    shell:
        "python {params.script:q} gather --config-json {params.cfg:q} --group {wildcards.group} "
        "--spectrum {input.spectrum:q} --rundir {params.rundir:q} --install {params.install:q} "
        "--workdir {params.workdir:q} --summary {output.summary:q} --training {output.training:q} 2> {log:q}"


rule demography_stairway_figures:
    input:
        summaries=[STAIRWAY_DIR / f"{g}.summary.tsv" for g in STAIRWAY_GROUPS],
        spectra=[STAIRWAY_DIR / f"{g}.spectrum.tsv" for g in STAIRWAY_GROUPS],
        colors=FIG_DIR / "colors.tsv",
    output:
        STAIRWAY_FIGURES,
    params:
        cfg=cfg_json("params", "figures", analysis="stairway_plot"),
        script=STAIRWAY_SCRIPT,
        groups=STAIRWAY_GROUPS,
        figdir=STAIRWAY_DIR / "figures",
    log:
        RESULTS / "logs" / "demography_stairway_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "demography_stairway_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --groups {params.groups} "
        "--summaries {input.summaries:q} --spectra {input.spectra:q} --colors {input.colors:q} "
        "--figdir {params.figdir:q} 2> {log:q}"


# ---- Panmixia test (permutation of group labels) ------------------------------------------------
# One job per pair for the observed labelling and its block bootstrap, one per share of
# the permutations; the gather step writes the summary and the null tables.
PANMIXIA_DIR = RESULTS / "demography" / "panmixia"
PANMIXIA_SCRIPT = Path(workflow.basedir) / "scripts" / "demography_panmixia.py"
_panmixia = moira_panmixia.ANALYSIS.settings(config)
PANMIXIA_CHUNKS = moira_panmixia.n_chunks(config)
PANMIXIA_PAIRS, PANMIXIA_CHROMS, PANMIXIA_FIGURES = [], [], []

if enable_analysis("panmixia", moira_panmixia):
    _policy = moira_groups.group_policy("panmixia", GROUPS, config["min_group_size"])
    PANMIXIA_PAIRS = moira_groups.symmetric_contrasts(CONTRASTS, [g for g in GROUPS if _policy[g] != "skip"])
    PANMIXIA_CHROMS = moira_panmixia.ANALYSIS.chromosomes(config)
    if PANMIXIA_PAIRS:
        PANMIXIA_FIGURES = figure_files(PANMIXIA_DIR / "figures", [
            f"panmixia_{what}_{c}" for c in PANMIXIA_PAIRS for what in ("null", "comparison", "residuals")])
        TARGETS += [PANMIXIA_DIR / "panmixia.tsv", *PANMIXIA_FIGURES]
    else:
        warn("panmixia: fewer than 2 groups reach the minimum group size; no panmixia test")
    dashboard_entry("panmixia", "Panmixia test (permutation of group labels)", PANMIXIA_FIGURES,
                    ([PANMIXIA_DIR / "panmixia.tsv"] if PANMIXIA_PAIRS else [])
                    + [PANMIXIA_DIR / f"{c}.{t}.tsv" for c in PANMIXIA_PAIRS for t in ("spectrum", "null")],
                    _panmixia,
                    ["permutation-panmixia", "derived-seeds"])

PANMIXIA_INPUTS = {
    "zarr": [STAGES / "profile" / _panmixia["profile"] / f"{c}.zarr" for c in PANMIXIA_CHROMS],
    "samples": CHECK_DIR / "samples.tsv",
}


rule demography_panmixia_observed:
    input:
        **PANMIXIA_INPUTS,
    output:
        row=PANMIXIA_DIR / "pairs" / "{contrast}.observed.tsv",
        spectrum=PANMIXIA_DIR / "{contrast}.spectrum.tsv",
    params:
        cfg=cfg_json("params", "regions", "seed", analysis="panmixia"),
        script=PANMIXIA_SCRIPT,
        chroms=PANMIXIA_CHROMS,
    wildcard_constraints:
        contrast="|".join(re.escape(c) for c in PANMIXIA_PAIRS) or "^$",
    log:
        RESULTS / "logs" / "demography_panmixia_observed" / "{contrast}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "demography_panmixia_observed" / "{contrast}.tsv"
    shell:
        "python {params.script:q} observed --config-json {params.cfg:q} --zarrs {input.zarr:q} "
        "--chroms {params.chroms} --samples {input.samples:q} --contrast {wildcards.contrast:q} "
        "--out-row {output.row:q} --out-spectrum {output.spectrum:q} 2> {log:q}"


rule demography_panmixia_permute:
    input:
        **PANMIXIA_INPUTS,
        observed=PANMIXIA_DIR / "pairs" / "{contrast}.observed.tsv",
    output:
        PANMIXIA_DIR / "pairs" / "{contrast}.null{chunk}.tsv",
    params:
        cfg=cfg_json("params", "regions", "seed", analysis="panmixia"),
        script=PANMIXIA_SCRIPT,
        chroms=PANMIXIA_CHROMS,
    wildcard_constraints:
        contrast="|".join(re.escape(c) for c in PANMIXIA_PAIRS) or "^$",
        chunk=r"\d+",
    log:
        RESULTS / "logs" / "demography_panmixia_permute" / "{contrast}_{chunk}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "demography_panmixia_permute" / "{contrast}_{chunk}.tsv"
    shell:
        "python {params.script:q} permute --config-json {params.cfg:q} --zarrs {input.zarr:q} "
        "--chroms {params.chroms} --samples {input.samples:q} --contrast {wildcards.contrast:q} "
        "--chunk {wildcards.chunk} --observed {input.observed:q} --out {output:q} 2> {log:q}"


rule demography_panmixia_gather:
    input:
        [PANMIXIA_DIR / "pairs" / f"{c}.observed.tsv" for c in PANMIXIA_PAIRS],
        [PANMIXIA_DIR / "pairs" / f"{c}.null{k}.tsv" for c in PANMIXIA_PAIRS
         for k in range(1, PANMIXIA_CHUNKS + 1)],
    output:
        summary=PANMIXIA_DIR / "panmixia.tsv",
        nulls=[PANMIXIA_DIR / f"{c}.null.tsv" for c in PANMIXIA_PAIRS],
    params:
        script=PANMIXIA_SCRIPT,
        contrasts=PANMIXIA_PAIRS,
        pairdir=PANMIXIA_DIR / "pairs",
        outdir=PANMIXIA_DIR,
        chunks=PANMIXIA_CHUNKS,
    log:
        RESULTS / "logs" / "demography_panmixia_gather.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "demography_panmixia_gather.tsv"
    shell:
        "python {params.script:q} gather --contrasts {params.contrasts:q} --pairdir {params.pairdir:q} "
        "--outdir {params.outdir:q} --chunks {params.chunks} 2> {log:q}"


rule demography_panmixia_figures:
    input:
        summary=PANMIXIA_DIR / "panmixia.tsv",
        nulls=[PANMIXIA_DIR / f"{c}.null.tsv" for c in PANMIXIA_PAIRS],
        spectra=[PANMIXIA_DIR / f"{c}.spectrum.tsv" for c in PANMIXIA_PAIRS],
        colors=FIG_DIR / "colors.tsv",
    output:
        PANMIXIA_FIGURES,
    params:
        cfg=cfg_json("figures"),
        script=PANMIXIA_SCRIPT,
        contrasts=PANMIXIA_PAIRS,
        outdir=PANMIXIA_DIR,
        figdir=PANMIXIA_DIR / "figures",
    log:
        RESULTS / "logs" / "demography_panmixia_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "demography_panmixia_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --contrasts {params.contrasts:q} "
        "--outdir {params.outdir:q} --colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"
