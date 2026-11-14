# Preparation: input check (groups, contrasts, samples) and, in later rules,
# data stages and the callable-site mask.

CHECK_DIR = RESULTS / "prep" / "input_check"


rule prep_input_check:
    input:
        vcf=config["input"]["vcf"]["files"],
    output:
        report=CHECK_DIR / "report.json",
        samples=CHECK_DIR / "samples.tsv",
    params:
        cfg=lambda wc: json.dumps(config),
        script=Path(workflow.basedir) / "scripts" / "prep_input_check.py",
    log:
        RESULTS / "logs" / "prep_input_check.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=2000,
    benchmark:
        RESULTS / "benchmarks" / "prep_input_check.tsv"
    shell:
        "python {params.script:q} --config-json {params.cfg:q} "
        "--report {output.report:q} --samples {output.samples:q} 2>&1 | tee {log:q}"


# ---- callable-site mask (per group and global, per chromosome) --------------
MASK_DIR = RESULTS / "prep" / "mask"
MASK_NAMES = ["global"] + list(GROUPS)
AUTOSOMES = [c for c, v in config["genome"]["chromosomes"].items() if v["type"] == "autosome"]
CHROMS = list(config["genome"]["chromosomes"])
MASK_SCRIPT = Path(workflow.basedir) / "scripts" / "prep_mask.py"


def mask_bed_path(mask, chrom):
    sub = "global" if mask == "global" else f"groups/{mask}"
    return MASK_DIR / sub / f"{chrom}.callable.bed.gz"


rule prep_mask_depth_hist:
    input:
        report=CHECK_DIR / "report.json",
        samples=CHECK_DIR / "samples.tsv",
    output:
        MASK_DIR / "stats" / "{chrom}.depth_hist.json",
    params:
        cfg=lambda wc: json.dumps(config),
        script=MASK_SCRIPT,
    log:
        RESULTS / "logs" / "prep_mask_depth_hist.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "prep_mask_depth_hist.{chrom}.tsv"
    shell:
        "python {params.script:q} hist --config-json {params.cfg:q} --samples {input.samples:q} "
        "--chrom {wildcards.chrom} --out {output:q} 2> {log:q}"


rule prep_mask_median:
    input:
        expand(MASK_DIR / "stats" / "{chrom}.depth_hist.json", chrom=CHROMS),
    output:
        MASK_DIR / "stats" / "depth_median.json",
    params:
        script=MASK_SCRIPT,
    log:
        RESULTS / "logs" / "prep_mask_median.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    shell:
        "python {params.script:q} median --hists {input:q} --out {output:q} 2> {log:q}"


rule prep_mask:
    input:
        samples=CHECK_DIR / "samples.tsv",
        medians=MASK_DIR / "stats" / "depth_median.json",
    output:
        expand(MASK_DIR / "{sub}" / "{{chrom}}.callable.bed.gz",
               sub=["global"] + [f"groups/{g}" for g in GROUPS]),
    params:
        cfg=lambda wc: json.dumps(config),
        script=MASK_SCRIPT,
    log:
        RESULTS / "logs" / "prep_mask.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 8000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "prep_mask.{chrom}.tsv"
    shell:
        "python {params.script:q} mask --config-json {params.cfg:q} --samples {input.samples:q} "
        "--chrom {wildcards.chrom} --medians {input.medians:q} 2>&1 | tee {log:q}"

