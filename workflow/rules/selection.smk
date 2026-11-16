# Selection: H12 per group in fixed SNP windows (phased data).
from moira import h12 as moira_h12

H12_DIR = RESULTS / "selection" / "h12"
H12_SCRIPT = Path(workflow.basedir) / "scripts" / "selection_h12.py"
_h12 = moira_h12.ANALYSIS.settings(config)
H12_MASKED = use_mask(config, "h12")
H12_GROUPS, H12_CHROMS, H12_FIGURES = [], [], []

if enable_analysis("h12", moira_h12):
    if not config["input"]["vcf"]["phased"]:
        warn("h12 needs a phased VCF (input.vcf.phased is false): skipped")
    else:
        _policy = moira_groups.group_policy("h12", GROUPS, config["min_group_size"])
        H12_GROUPS = [g for g in GROUPS if _policy[g] != "skip"]
        H12_CHROMS = moira_h12.ANALYSIS.chromosomes(config)
        if not H12_GROUPS:
            warn("h12: no group reaches the minimum group size; no H12 computed")
        H12_FIGURES = figure_files(H12_DIR / "figures", [f"h12_{g}" for g in H12_GROUPS])
        TARGETS += [*(H12_DIR / f"{g}.h12.tsv" for g in H12_GROUPS), *H12_FIGURES]
    dashboard_entry("h12", "H12 (Garud) in fixed SNP windows", H12_FIGURES,
                    [H12_DIR / f"{g}.h12.tsv" for g in H12_GROUPS], _h12,
                    ["h12-site-filter", "scikit-allel2-version"],
                    [] if config["input"]["vcf"]["phased"] else ["skipped: the VCF is not declared phased"])


rule selection_h12_scan:
    input:
        bcf=STAGES / "group" / "{group}" / ("masked" if H12_MASKED else "unmasked") / "biallelic" / "{chrom}.bcf",
    output:
        H12_DIR / "chromosomes" / "{group}" / "{chrom}.tsv",
    params:
        cfg=cfg_json("params", "regions", analysis="h12"),
        script=H12_SCRIPT,
    log:
        RESULTS / "logs" / "selection_h12_scan" / "{group}.{chrom}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "selection_h12_scan" / "{group}.{chrom}.tsv"
    shell:
        "python {params.script:q} scan --config-json {params.cfg:q} --group {wildcards.group} "
        "--chrom {wildcards.chrom} --bcf {input.bcf:q} --out {output:q} 2> {log:q}"


rule selection_h12_gather:
    input:
        lambda wc: [H12_DIR / "chromosomes" / wc.group / f"{c}.tsv" for c in H12_CHROMS],
    output:
        H12_DIR / "{group}.h12.tsv",
    params:
        script=H12_SCRIPT,
    log:
        RESULTS / "logs" / "selection_h12_gather" / "{group}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "selection_h12_gather" / "{group}.tsv"
    shell:
        "python {params.script:q} gather --parts {input:q} --out {output:q} 2> {log:q}"


rule selection_h12_figures:
    input:
        tables=[H12_DIR / f"{g}.h12.tsv" for g in H12_GROUPS],
        colors=FIG_DIR / "colors.tsv",
    output:
        H12_FIGURES,
    params:
        cfg=cfg_json("params", "figures", "input", "genome", analysis="h12"),
        script=H12_SCRIPT,
        groups=H12_GROUPS,
        figdir=H12_DIR / "figures",
    log:
        RESULTS / "logs" / "selection_h12_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "selection_h12_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --groups {params.groups:q} "
        "--tables {input.tables:q} --colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"
