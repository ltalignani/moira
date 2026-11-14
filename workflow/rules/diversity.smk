# Diversity: pi, Watterson theta, Tajima's D and Fst (more analyses follow in later tickets).
# Uses _FIG_FORMATS from structure.smk, included before this file.
from moira import pi_theta_tajima as moira_ptt
import shlex

from moira.mask import mask_path, use_mask

PTT_DIR = RESULTS / "diversity" / "pi_theta_tajima"
PTT_SCRIPT = Path(workflow.basedir) / "scripts" / "diversity_pi_theta_tajima.py"
PTT_MASKED = use_mask(config, "pi_theta_tajima")

if "pi_theta_tajima" in config["analyses"]:
    try:
        moira_ptt.validate(config)
    except moira_config.ConfigError as exc:
        raise WorkflowError(str(exc))
    for _msg in moira_groups.policy_messages("pi_theta_tajima", GROUPS, config["min_group_size"]):
        logger.warning(_msg)
    if not PTT_MASKED:
        _denominator = ("the length of region set '" + moira_ptt.settings(config)["region_set"] + "'"
                        if moira_ptt.settings(config).get("region_set") else "chromosome length")
        logger.warning("pi_theta_tajima: no callable mask (params.pi_theta_tajima.use_mask is false); "
                       f"windows are plain genomic windows and {_denominator} is the denominator")
    PTT_CHROMS = moira_ptt.selected_chromosomes(config)
    PTT_GROUPS = list(GROUPS)
    PTT_FIGURES = [PTT_DIR / "figures" / f"pi_theta_tajima_{s}.{e}" for s in moira_ptt.STATS for e in _FIG_FORMATS]
    TARGETS += [*(PTT_DIR / f"{g}.windows.tsv" for g in PTT_GROUPS), *PTT_FIGURES]
else:
    PTT_CHROMS, PTT_GROUPS, PTT_FIGURES = [], [], []


def ptt_mask(wildcards):
    m = mask_path(config, "pi_theta_tajima", wildcards.chrom, wildcards.group)
    return [m] if m else []


rule diversity_pi_theta_tajima_compute:
    input:
        bcf=STAGES / "group" / "{group}" / ("masked" if PTT_MASKED else "unmasked") / "multiallelic" / "{chrom}.bcf",
        mask=ptt_mask,
    output:
        PTT_DIR / "chromosomes" / "{group}" / "{chrom}.tsv",
    params:
        cfg=cfg_json("params", "regions", "input"),
        script=PTT_SCRIPT,
        mask=lambda wc, input: f"--mask {shlex.quote(str(input.mask[0]))}" if input.mask else "",
    log:
        RESULTS / "logs" / "diversity_pi_theta_tajima_compute" / "{group}.{chrom}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "diversity_pi_theta_tajima_compute" / "{group}.{chrom}.tsv"
    shell:
        "python {params.script:q} compute --config-json {params.cfg:q} --chrom {wildcards.chrom} "
        "--bcf {input.bcf:q} {params.mask} --out {output:q} 2> {log:q}"


rule diversity_pi_theta_tajima_gather:
    input:
        lambda wc: [PTT_DIR / "chromosomes" / wc.group / f"{c}.tsv" for c in PTT_CHROMS],
    output:
        PTT_DIR / "{group}.windows.tsv",
    params:
        script=PTT_SCRIPT,
    log:
        RESULTS / "logs" / "diversity_pi_theta_tajima_gather" / "{group}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 1000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "diversity_pi_theta_tajima_gather" / "{group}.tsv"
    shell:
        "python {params.script:q} gather --parts {input:q} --out {output:q} 2> {log:q}"


rule diversity_pi_theta_tajima_figures:
    input:
        tables=[PTT_DIR / f"{g}.windows.tsv" for g in PTT_GROUPS],
        colors=FIG_DIR / "colors.tsv",
    output:
        PTT_FIGURES,
    params:
        cfg=cfg_json("figures"),
        script=PTT_SCRIPT,
        groups=PTT_GROUPS,
        figdir=PTT_DIR / "figures",
    log:
        RESULTS / "logs" / "diversity_pi_theta_tajima_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 2000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "diversity_pi_theta_tajima_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --tables {input.tables:q} "
        "--groups {params.groups:q} --colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"


# ---- Fst (Hudson, block jackknife) --------------------------------------------------------------
from moira import fst as moira_fst

FST_DIR = RESULTS / "diversity" / "fst"
FST_SCRIPT = Path(workflow.basedir) / "scripts" / "diversity_fst.py"
_fst = moira_fst.settings(config)

if "fst" in config["analyses"]:
    try:
        moira_fst.validate(config)
    except moira_config.ConfigError as exc:
        raise WorkflowError(str(exc))
    for _msg in moira_groups.policy_messages("fst", GROUPS, config["min_group_size"]):
        logger.warning(_msg)
    _policy = moira_groups.group_policy("fst", GROUPS, config["min_group_size"])
    FST_GROUPS = [g for g in GROUPS if _policy[g] != "skip"]
    FST_PAIRS = moira_fst.pairs(FST_GROUPS)
    FST_CHROMS = moira_fst.selected_chromosomes(config)
    if not FST_PAIRS:
        logger.warning("fst: fewer than 2 groups reach the minimum group size; no Fst computed")
else:
    FST_GROUPS, FST_PAIRS, FST_CHROMS = [], [], []
FST_FIGURES = [FST_DIR / "figures" / f"fst_heatmap.{e}" for e in _FIG_FORMATS] if FST_PAIRS else []
if FST_PAIRS:
    TARGETS += [FST_DIR / "fst.tsv", *FST_FIGURES]


rule diversity_fst_compute:
    input:
        zarr=expand(STAGES / "profile" / _fst["profile"] / "{chrom}.zarr", chrom=FST_CHROMS),
        samples=CHECK_DIR / "samples.tsv",
    output:
        FST_DIR / "pairs" / "{group1}_vs_{group2}.tsv",
    params:
        cfg=cfg_json("params", "regions"),
        script=FST_SCRIPT,
        chroms=FST_CHROMS,
    wildcard_constraints:
        group1="|".join(GROUPS),
        group2="|".join(GROUPS),
    log:
        RESULTS / "logs" / "diversity_fst_compute" / "{group1}_vs_{group2}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 8000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "diversity_fst_compute" / "{group1}_vs_{group2}.tsv"
    shell:
        "python {params.script:q} compute --config-json {params.cfg:q} --zarrs {input.zarr:q} "
        "--chroms {params.chroms} --samples {input.samples:q} --group1 {wildcards.group1:q} "
        "--group2 {wildcards.group2:q} --out {output:q} 2> {log:q}"


rule diversity_fst_gather:
    input:
        [FST_DIR / "pairs" / f"{a}_vs_{b}.tsv" for a, b in FST_PAIRS],
    output:
        fst=FST_DIR / "fst.tsv",
        se=FST_DIR / "fst_se.tsv",
        z=FST_DIR / "fst_zscore.tsv",
        pairs=FST_DIR / "fst_pairs.tsv",
    params:
        script=FST_SCRIPT,
        groups=FST_GROUPS,
        outdir=FST_DIR,
    log:
        RESULTS / "logs" / "diversity_fst_gather.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 1000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "diversity_fst_gather.tsv"
    shell:
        "python {params.script:q} gather --parts {input:q} --groups {params.groups:q} "
        "--outdir {params.outdir:q} 2> {log:q}"


rule diversity_fst_figures:
    input:
        fst=FST_DIR / "fst.tsv",
        z=FST_DIR / "fst_zscore.tsv",
        colors=FIG_DIR / "colors.tsv",
    output:
        FST_FIGURES,
    params:
        cfg=cfg_json("figures"),
        script=FST_SCRIPT,
        outdir=FST_DIR,
        figdir=FST_DIR / "figures",
    log:
        RESULTS / "logs" / "diversity_fst_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 2000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "diversity_fst_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --outdir {params.outdir:q} "
        "--colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"
