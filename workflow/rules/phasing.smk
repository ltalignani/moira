# Phasing (optional module `phasing`): SHAPEIT5 phase_common on the unmasked raw
# biallelic stage, every group sample together, one whole-chromosome run per
# chromosome, giving the phased stage (stages/phased/) the haplotype-based
# analyses read. Built on demand: only the chromosomes those analyses ask for.
from moira import phasing as moira_phasing
from moira.analyses import ANALYSES
from moira.haplotypes import needs_haplotypes
from moira.resources import attempt_mem

PHASING_SCRIPT = Path(workflow.basedir) / "scripts" / "phasing.py"
_phasing = moira_phasing.ANALYSIS.settings(config)
PHASING_MAP = moira_phasing.map_file(config)  # None for a constant rate
PHASING_SUMMARY = RESULTS / "prep" / "phasing" / "summary.tsv"  # the run summary, one row per chromosome

if enable_analysis("phasing", moira_phasing):
    _problems = [p for p in [moira_phasing.sample_problem(GROUPS)] if p]
    if PHASING_MAP:
        _problems += moira_phasing.map_problems(PHASING_MAP, moira_phasing.phased_chromosomes(config))
    if _problems:
        raise WorkflowError("Invalid Moira configuration:\n  - " + "\n  - ".join(_problems))
    if not FROM_PHASED_STAGE:
        _hap_analyses = ", ".join(a for a in ANALYSES if needs_haplotypes(a))
        warn(f"phasing is enabled but no haplotype-based analysis is ({_hap_analyses}): phasing not run")
    elif config["input"]["vcf"]["phased"]:
        logger.info("phasing: the haplotype-based analyses read Moira's phased stage, not the raw VCF "
                    "declared phased")
    if FROM_PHASED_STAGE:
        TARGETS.append(PHASING_SUMMARY)
        # shown first in the selection section (analyses.ANALYSES["phasing"]["dashboard_section"])
        dashboard_entry("phasing", "Phasing (SHAPEIT5 phase_common)", [], [PHASING_SUMMARY], _phasing)


rule phasing_run:
    input:
        bcf=STAGES / "biallelic" / "{chrom}.bcf",
        csi=STAGES / "biallelic" / "{chrom}.bcf.csi",
        genetic_map=[PHASING_MAP] if PHASING_MAP else [],  # a change of the map file phases again
    output:
        multiext(str(PHASED_STAGE_DIR / "{chrom}"), ".bcf", ".bcf.csi"),
        summary=PHASED_STAGE_DIR / "{chrom}.summary.tsv",
    wildcard_constraints:
        chrom="|".join(re.escape(c) for c in CHROMS),
    params:
        cfg=cfg_json("input", "species", "params", "seed", analysis="phasing"),
        script=PHASING_SCRIPT,
        binary=(config.get("tools") or {}).get("shapeit5", ""),
        bcf=lambda wc: PHASED_STAGE_DIR / f"{wc.chrom}.bcf",
        shapeit5_log=lambda wc: RESULTS / "logs" / f"phasing_run.{wc.chrom}.shapeit5.log",
    log:
        RESULTS / "logs" / "phasing_run.{chrom}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: _phasing["threads"]
    resources:
        mem_mb=attempt_mem(8000),
    benchmark:
        RESULTS / "benchmarks" / "phasing_run.{chrom}.tsv"
    shell:
        "python {params.script:q} --config-json {params.cfg:q} --binary {params.binary:q} "
        "--chrom {wildcards.chrom} --src {input.bcf:q} --out {params.bcf:q} --summary {output.summary:q} "
        "--threads {threads} --shapeit5-log {params.shapeit5_log:q} 2> {log:q}"


rule phasing_summary:
    input:
        lambda wc: [PHASED_STAGE_DIR / f"{c}.summary.tsv" for c in moira_phasing.phased_chromosomes(config)],
    output:
        PHASING_SUMMARY,
    params:
        script=STAGE_SCRIPT,
    log:
        RESULTS / "logs" / "phasing_summary.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "phasing_summary.tsv"
    shell:
        "python {params.script:q} concat --parts {input:q} --out {output:q} 2> {log:q}"
