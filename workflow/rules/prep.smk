# Preparation: input check (groups, contrasts, samples) and, in later rules,
# data stages and the callable-site mask.
import re

CHECK_DIR = RESULTS / "prep" / "input_check"


rule prep_input_check:
    input:
        vcf=config["input"]["vcf"]["files"],
    output:
        report=CHECK_DIR / "report.json",
        samples=CHECK_DIR / "samples.tsv",
    params:
        cfg=cfg_json("input", "genome", "analyses", "min_group_size"),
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
CHROMS = list(config["genome"]["chromosomes"])
MASK_SCRIPT = Path(workflow.basedir) / "scripts" / "prep_mask.py"


rule prep_mask_depth_hist:
    input:
        report=CHECK_DIR / "report.json",
        samples=CHECK_DIR / "samples.tsv",
    output:
        MASK_DIR / "stats" / "{chrom}.depth_hist.json",
    params:
        cfg=cfg_json("input"),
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
    benchmark:
        RESULTS / "benchmarks" / "prep_mask_median.tsv"
    resources:
        mem_mb=lambda wc, attempt: 2000 * attempt,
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
        cfg=cfg_json("input", "paths", "dataset", "mask"),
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



# ---- data stages (derived on demand, in the scratch directory) ---------------
STAGES = SCRATCH / "stages"
STAGE_SCRIPT = Path(workflow.basedir) / "scripts" / "prep_stage.py"


def profile_uses_mask(wildcards):
    from moira.stages import profile
    return [MASK_DIR / "global" / f"{wildcards.chrom}.callable.bed.gz"] if profile(config, wildcards.profile)["mask"] else []


def group_mask(wildcards):
    if wildcards.masking == "masked":
        return [MASK_DIR / "groups" / wildcards.group / f"{wildcards.chrom}.callable.bed.gz"]
    return []


wildcard_constraints:
    chrom="|".join(re.escape(c) for c in CHROMS),
    group="|".join(re.escape(g) for g in GROUPS),
    masking="masked|unmasked",
    kind="biallelic|multiallelic",


rule stage_subset:
    input:
        vcf=config["input"]["vcf"]["files"],
        samples=CHECK_DIR / "samples.tsv",
    output:
        multiext(str(STAGES / "subset" / "{chrom}"), ".bcf", ".bcf.csi"),
    params:
        cfg=cfg_json("input"),
        script=STAGE_SCRIPT,
        bcf=lambda wc: STAGES / "subset" / f"{wc.chrom}.bcf",
    log:
        RESULTS / "logs" / "stage_subset.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 4
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "stage_subset.{chrom}.tsv"
    shell:
        "python {params.script:q} subset --config-json {params.cfg:q} --chrom {wildcards.chrom} "
        "--samples {input.samples:q} --out {params.bcf:q} 2> {log:q}"


rule stage_biallelic:
    input:
        STAGES / "subset" / "{chrom}.bcf",
    output:
        multiext(str(STAGES / "biallelic" / "{chrom}"), ".bcf", ".bcf.csi"),
    params:
        script=STAGE_SCRIPT,
        bcf=lambda wc: STAGES / "biallelic" / f"{wc.chrom}.bcf",
    log:
        RESULTS / "logs" / "stage_biallelic.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 4
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "stage_biallelic.{chrom}.tsv"
    shell:
        "python {params.script:q} biallelic --src {input:q} --out {params.bcf:q} 2> {log:q}"


rule stage_multiallelic:
    input:
        STAGES / "subset" / "{chrom}.bcf",
    output:
        multiext(str(STAGES / "multiallelic" / "{chrom}"), ".bcf", ".bcf.csi"),
    params:
        script=STAGE_SCRIPT,
        bcf=lambda wc: STAGES / "multiallelic" / f"{wc.chrom}.bcf",
    log:
        RESULTS / "logs" / "stage_multiallelic.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 4
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "stage_multiallelic.{chrom}.tsv"
    shell:
        "python {params.script:q} multiallelic --src {input:q} --out {params.bcf:q} 2> {log:q}"


# single-use intermediate of a profile: temporary
rule stage_profile_filtered:
    input:
        bcf=STAGES / "biallelic" / "{chrom}.bcf",
        mask=profile_uses_mask,
    output:
        temp(STAGES / "profile" / "{profile}" / "{chrom}.filtered.bcf"),
    params:
        cfg=cfg_json("paths", "dataset", "filters"),
        script=STAGE_SCRIPT,
    log:
        RESULTS / "logs" / "stage_profile_filtered.{profile}.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 4
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "stage_profile_filtered.{profile}.{chrom}.tsv"
    shell:
        "python {params.script:q} filtered --config-json {params.cfg:q} --profile {wildcards.profile} "
        "--chrom {wildcards.chrom} --src {input.bcf:q} --out {output:q} 2> {log:q}"


rule stage_profile:
    input:
        STAGES / "profile" / "{profile}" / "{chrom}.filtered.bcf",
    output:
        multiext(str(STAGES / "profile" / "{profile}" / "{chrom}"), ".bcf", ".bcf.csi"),
    params:
        cfg=cfg_json("filters"),
        script=STAGE_SCRIPT,
        bcf=lambda wc: STAGES / "profile" / wc.profile / f"{wc.chrom}.bcf",
    log:
        RESULTS / "logs" / "stage_profile.{profile}.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 4
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "stage_profile.{profile}.{chrom}.tsv"
    shell:
        "python {params.script:q} finalize --config-json {params.cfg:q} --profile {wildcards.profile} "
        "--chrom {wildcards.chrom} --src {input:q} --out {params.bcf:q} 2> {log:q}"


rule stage_vcf:
    input:
        STAGES / "profile" / "{profile}" / "{chrom}.bcf",
    output:
        multiext(str(STAGES / "profile" / "{profile}" / "{chrom}"), ".vcf.gz", ".vcf.gz.tbi"),
    params:
        script=STAGE_SCRIPT,
        vcf=lambda wc: STAGES / "profile" / wc.profile / f"{wc.chrom}.vcf.gz",
    log:
        RESULTS / "logs" / "stage_vcf.{profile}.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 2
    benchmark:
        RESULTS / "benchmarks" / "stage_vcf.{profile}.{chrom}.tsv"
    resources:
        mem_mb=lambda wc, attempt: 2000 * attempt,
    shell:
        "python {params.script:q} vcf --src {input:q} --out {params.vcf:q} 2> {log:q}"


rule stage_zarr:
    input:
        STAGES / "profile" / "{profile}" / "{chrom}.vcf.gz",
    output:
        directory(STAGES / "profile" / "{profile}" / "{chrom}.zarr"),
    params:
        script=STAGE_SCRIPT,
    log:
        RESULTS / "logs" / "stage_zarr.{profile}.{chrom}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 8000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "stage_zarr.{profile}.{chrom}.tsv"
    shell:
        "python {params.script:q} zarr --src {input:q} --out {output:q} 2> {log:q}"


rule stage_plink:
    input:
        STAGES / "profile" / "{profile}" / "{chrom}.bcf",
    output:
        multiext(str(STAGES / "profile" / "{profile}" / "{chrom}.plink"), ".bed", ".bim", ".fam"),
    params:
        script=STAGE_SCRIPT,
        prefix=lambda wc: STAGES / "profile" / wc.profile / f"{wc.chrom}.plink",
    log:
        RESULTS / "logs" / "stage_plink.{profile}.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 4
    benchmark:
        RESULTS / "benchmarks" / "stage_plink.{profile}.{chrom}.tsv"
    resources:
        mem_mb=lambda wc, attempt: 2000 * attempt,
    shell:
        "python {params.script:q} plink --src {input:q} --out {params.prefix:q} 2> {log:q}"


rule stage_group:
    input:
        samples=CHECK_DIR / "samples.tsv",
        src=STAGES / "subset" / "{chrom}.bcf",
        mask=group_mask,
    output:
        multiext(str(STAGES / "group" / "{group}" / "{masking}" / "{kind}" / "{chrom}"), ".bcf", ".bcf.csi"),
    params:
        cfg=cfg_json("paths", "dataset"),
        script=STAGE_SCRIPT,
        bcf=lambda wc: STAGES / "group" / wc.group / wc.masking / wc.kind / f"{wc.chrom}.bcf",
    log:
        RESULTS / "logs" / "stage_group.{group}.{masking}.{kind}.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 4
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "stage_group.{group}.{masking}.{kind}.{chrom}.tsv"
    shell:
        "python {params.script:q} group --config-json {params.cfg:q} --group {wildcards.group} "
        "--chrom {wildcards.chrom} --kind {wildcards.kind} --masked {wildcards.masking} "
        "--samples {input.samples:q} --src {input.src:q} --out {params.bcf:q} 2> {log:q}"
