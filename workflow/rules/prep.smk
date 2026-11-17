# Preparation: input check (groups, contrasts, samples) and, in later rules,
# data stages and the callable-site mask.
import re
import shlex
from typing import NamedTuple

from moira import haplotypes as moira_haplotypes

CHECK_DIR = RESULTS / "prep" / "input_check"


PHASED_FILES = (config["input"].get("phased_vcf") or {}).get("files", [])


rule prep_input_check:
    input:
        vcf=config["input"]["vcf"]["files"],
        phased=PHASED_FILES,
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
        mem_mb=attempt_mem(4000),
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
        mem_mb=attempt_mem(2000),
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
        mem_mb=attempt_mem(8000),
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
        mem_mb=attempt_mem(4000),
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
        mem_mb=attempt_mem(4000),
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
        mem_mb=attempt_mem(4000),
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
        masked=lambda wc, input: "masked" if input.mask else "unmasked",
    log:
        RESULTS / "logs" / "stage_profile_filtered.{profile}.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 4
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "stage_profile_filtered.{profile}.{chrom}.tsv"
    shell:
        "python {params.script:q} filtered --config-json {params.cfg:q} --profile {wildcards.profile} "
        "--chrom {wildcards.chrom} --masked {params.masked} --src {input.bcf:q} --out {output:q} 2> {log:q}"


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
        mem_mb=attempt_mem(4000),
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
        mem_mb=attempt_mem(2000),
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
        mem_mb=attempt_mem(8000),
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
        mem_mb=attempt_mem(2000),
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
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "stage_group.{group}.{masking}.{kind}.{chrom}.tsv"
    shell:
        "python {params.script:q} group --config-json {params.cfg:q} --group {wildcards.group} "
        "--chrom {wildcards.chrom} --kind {wildcards.kind} --masked {wildcards.masking} "
        "--samples {input.samples:q} --src {input.src:q} --out {params.bcf:q} 2> {log:q}"


# ---- haplotype source and phased VCF stages -----------------------------------
HAPLOTYPE_SOURCE = moira_haplotypes.source(config)
FROM_PHASED_VCF = HAPLOTYPE_SOURCE == "phased_vcf"  # haplotypes read from the phased VCF's stages
FROM_PHASED_STAGE = HAPLOTYPE_SOURCE == "phased_stage"  # haplotypes estimated by Moira's phasing
FROM_PHASED = FROM_PHASED_VCF or FROM_PHASED_STAGE  # haplotypes read from PHASED_STAGES
PHASED = None  # what the phased VCF holds, read at workflow start
PHASED_VCF_STAGES = STAGES / "phased_vcf"  # the phased VCF reconciled with the raw biallelic stage
PHASED_STAGE_DIR = STAGES / "phased"  # Moira's phased stage (rules/phasing.smk)
# root of the haplotype stages the analyses read (group subsets, profiles, zarr)
PHASED_STAGES = PHASED_STAGE_DIR if FROM_PHASED_STAGE else PHASED_VCF_STAGES
RECONCILIATION = RESULTS / "prep" / "phased_vcf" / "reconciliation.tsv"
RECONCILED_CHROMS = set()  # chromosomes some haplotype-based analysis reads from the phased VCF

if FROM_PHASED_VCF and any(moira_haplotypes.needs_haplotypes(a) for a in config["analyses"]):
    try:
        PHASED = moira_haplotypes.read_phased(config, GROUPS)
    except moira_config.ConfigError as exc:
        raise WorkflowError(str(exc))
    if PHASED["missing_samples"]:
        warn(moira_haplotypes.missing_samples_message(PHASED["missing_samples"]))
    _absent = [c for c in CHROMS if c not in PHASED["chroms"]]
    if _absent:
        warn(moira_haplotypes.missing_chromosomes_message(_absent))


class HaplotypeInputs(NamedTuple):
    groups: list  # groups that run
    chroms: list  # chromosomes analysed
    notes: list  # dashboard notes
    tables: list  # extra dashboard tables


def haplotype_inputs(name, chroms):
    """For an enabled haplotype-based analysis: no group when there are no phased
    haplotypes; with the phased VCF, the minimum group size is checked again on the
    samples it holds and the chromosomes it lacks are left out."""
    min_size = config["min_group_size"]
    if HAPLOTYPE_SOURCE is None:
        warn(f"{name} needs a phased VCF (no input.phased_vcf and input.vcf.phased is false): skipped")
        return HaplotypeInputs([], [], ["skipped: no phased VCF and the raw VCF is not declared phased"], [])
    if not FROM_PHASED_VCF:
        policy = moira_groups.group_policy(name, GROUPS, min_size)
        note = "haplotypes: raw VCF (declared phased)"
        if FROM_PHASED_STAGE:
            note = "haplotypes: phased stage (Moira's phasing)" + (
                " (the raw VCF, declared phased, is not used for haplotypes)" if config["input"]["vcf"]["phased"]
                else "")
        return HaplotypeInputs([g for g in GROUPS if policy[g] != "skip"], chroms, [note], [])
    present = PHASED["groups"]
    policy = moira_groups.group_policy(name, present, min_size)
    for g in GROUPS:
        if policy[g] == "skip" and len(GROUPS[g]) >= min_size:
            warn(f"{name}: group '{g}' has {len(present[g])} samples in the phased VCF (< {min_size}); skipped")
    kept = [c for c in chroms if c in PHASED["chroms"]]
    RECONCILED_CHROMS.update(kept)
    note = "haplotypes: phased VCF" + (" (the raw VCF, declared phased, is not used for haplotypes)"
                                       if config["input"]["vcf"]["phased"] else "")
    if kept:
        TARGETS.append(RECONCILIATION)
    return HaplotypeInputs([g for g in GROUPS if policy[g] != "skip"], kept,
                           [note, "sites of the phased VCF kept and left out per chromosome: see the "
                                  "reconciliation table"],
                           [RECONCILIATION] if kept else [])


def h12_bcf(group, chrom, masked):
    """The group's phased haplotypes for H12: the group stage of the phased VCF, of
    the phased stage or of the raw VCF."""
    masking = "masked" if masked else "unmasked"
    if FROM_PHASED:
        return PHASED_STAGES / "group" / group / masking / f"{chrom}.bcf"
    return STAGES / "group" / group / masking / "biallelic" / f"{chrom}.bcf"


def haplotype_zarr(profile, chrom):
    """A filter profile's zarr of phased haplotypes: from the phased VCF, the phased
    stage or the raw VCF."""
    if FROM_PHASED:
        return PHASED_STAGES / "profile" / profile / f"{chrom}.zarr"
    return STAGES / "profile" / profile / f"{chrom}.zarr"


def reconciliation_counts(chrom):
    """The phased VCF stage's table of sites kept and left out on a chromosome."""
    return PHASED_VCF_STAGES / f"{chrom}.counts.tsv"


def reconciliation_input(chrom):
    """The reconciliation table of a chromosome when read from the phased VCF."""
    return [reconciliation_counts(chrom)] if FROM_PHASED_VCF else []


def reconciliation_option(chrom):
    """The reconciliation table as an option of a haplotype-based analysis' script
    (logged there), or nothing."""
    return " ".join(f"--reconciliation {shlex.quote(str(p))}" for p in reconciliation_input(chrom))


rule stage_phased_vcf:
    input:
        phased=PHASED_FILES,
        raw=STAGES / "biallelic" / "{chrom}.bcf",
        samples=CHECK_DIR / "samples.tsv",
    output:
        multiext(str(PHASED_VCF_STAGES / "{chrom}"), ".bcf", ".bcf.csi"),
        counts=reconciliation_counts("{chrom}"),
    params:
        cfg=cfg_json("input"),
        script=STAGE_SCRIPT,
        bcf=lambda wc: PHASED_VCF_STAGES / f"{wc.chrom}.bcf",
    log:
        RESULTS / "logs" / "stage_phased_vcf.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 4
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "stage_phased_vcf.{chrom}.tsv"
    shell:
        "python {params.script:q} phased --config-json {params.cfg:q} --chrom {wildcards.chrom} "
        "--samples {input.samples:q} --raw {input.raw:q} --out {params.bcf:q} --counts {output.counts:q} "
        "2> {log:q}"


rule stage_phased_group:
    input:
        samples=CHECK_DIR / "samples.tsv",
        src=PHASED_STAGES / "{chrom}.bcf",
        mask=group_mask,
    output:
        multiext(str(PHASED_STAGES / "group" / "{group}" / "{masking}" / "{chrom}"), ".bcf", ".bcf.csi"),
    params:
        cfg=cfg_json("paths", "dataset"),
        script=STAGE_SCRIPT,
        bcf=lambda wc: PHASED_STAGES / "group" / wc.group / wc.masking / f"{wc.chrom}.bcf",
    log:
        RESULTS / "logs" / "stage_phased_group.{group}.{masking}.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 4
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "stage_phased_group.{group}.{masking}.{chrom}.tsv"
    shell:
        "python {params.script:q} group --config-json {params.cfg:q} --group {wildcards.group} "
        "--chrom {wildcards.chrom} --kind biallelic --masked {wildcards.masking} --present-only "
        "--samples {input.samples:q} --src {input.src:q} --out {params.bcf:q} 2> {log:q}"


rule stage_phased_profile:
    input:
        bcf=PHASED_STAGES / "{chrom}.bcf",
        mask=profile_uses_mask,
    output:
        multiext(str(PHASED_STAGES / "profile" / "{profile}" / "{chrom}"), ".vcf.gz", ".vcf.gz.tbi"),
    params:
        cfg=cfg_json("paths", "dataset", "filters"),
        script=STAGE_SCRIPT,
        masked=lambda wc, input: "masked" if input.mask else "unmasked",
        vcf=lambda wc: PHASED_STAGES / "profile" / wc.profile / f"{wc.chrom}.vcf.gz",
    log:
        RESULTS / "logs" / "stage_phased_profile.{profile}.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 4
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "stage_phased_profile.{profile}.{chrom}.tsv"
    shell:
        "python {params.script:q} phased-profile --config-json {params.cfg:q} --profile {wildcards.profile} "
        "--chrom {wildcards.chrom} --masked {params.masked} --src {input.bcf:q} --out {params.vcf:q} 2> {log:q}"


rule stage_phased_zarr:
    input:
        PHASED_STAGES / "profile" / "{profile}" / "{chrom}.vcf.gz",
    output:
        directory(PHASED_STAGES / "profile" / "{profile}" / "{chrom}.zarr"),
    params:
        script=STAGE_SCRIPT,
    log:
        RESULTS / "logs" / "stage_phased_zarr.{profile}.{chrom}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(8000),
    benchmark:
        RESULTS / "benchmarks" / "stage_phased_zarr.{profile}.{chrom}.tsv"
    shell:
        "python {params.script:q} zarr --src {input:q} --out {output:q} 2> {log:q}"


rule prep_phased_reconciliation:
    input:
        lambda wc: [reconciliation_counts(c) for c in CHROMS if c in RECONCILED_CHROMS],
    output:
        RECONCILIATION,
    params:
        script=STAGE_SCRIPT,
    log:
        RESULTS / "logs" / "prep_phased_reconciliation.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "prep_phased_reconciliation.tsv"
    shell:
        "python {params.script:q} concat --parts {input:q} --out {output:q} 2> {log:q}"
