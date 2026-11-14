# Diversity: pi, Watterson theta and Tajima's D (more analyses follow in later tickets).
from moira import pi_theta_tajima as moira_ptt
from moira.mask import use_mask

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
        logger.warning("pi_theta_tajima: no callable mask (params.pi_theta_tajima.use_mask is false); "
                       "windows are genomic windows and chromosome length is the denominator")
    PTT_CHROMS = moira_ptt.selected_chromosomes(config)
    PTT_GROUPS = list(GROUPS)
    PTT_FIGURES = [PTT_DIR / "figures" / f"pi_theta_tajima_{s}.{e}" for s in moira_ptt.STATS for e in _FIG_FORMATS]
    TARGETS += [*(PTT_DIR / f"{g}.windows.tsv" for g in PTT_GROUPS), *PTT_FIGURES]
else:
    PTT_CHROMS, PTT_GROUPS, PTT_FIGURES = [], [], []


def ptt_mask(wildcards):
    return [MASK_DIR / "groups" / wildcards.group / f"{wildcards.chrom}.callable.bed.gz"] if PTT_MASKED else []


rule diversity_pi_theta_tajima_compute:
    input:
        bcf=STAGES / "group" / "{group}" / ("masked" if PTT_MASKED else "unmasked") / "multiallelic" / "{chrom}.bcf",
        mask=ptt_mask,
    output:
        PTT_DIR / "chromosomes" / "{group}" / "{chrom}.tsv",
    params:
        cfg=cfg_json("params", "regions", "input"),
        script=PTT_SCRIPT,
        mask=lambda wc, input: f"--mask {input.mask[0]}" if input.mask else "",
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
