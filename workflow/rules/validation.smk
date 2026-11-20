# `snakemake validate`: compare Moira outputs with the references of the manifest.
# The report (validation/report.tsv) is always written; the target fails only
# when a class A check fails. A switch_error entry reads the phased stage.
import yaml

from moira.resources import attempt_mem

VAL_DIR = RESULTS / "validation"
_manifest = (config.get("validation") or {}).get("manifest")
_entries = []
if _manifest and Path(_manifest).is_file():
    _entries = (yaml.safe_load(Path(_manifest).read_text()) or {}).get("references") or []
_entries = [e for e in _entries if isinstance(e, dict)]  # malformed entries are reported by the script
VAL_INPUTS = [RESULTS / e["output"] for e in _entries
              if "output" in e and e.get("analysis") in config["analyses"]]
# the phased stage compared by switch_error entries, {chrom: BCF}; empty when phasing does not run
VAL_PHASED_STAGE = ({c: PHASED_STAGE_DIR / f"{c}.bcf" for c in moira_phasing.phased_chromosomes(config)}
                    if FROM_PHASED_STAGE and any(e.get("kind") == "switch_error" for e in _entries) else {})
VAL_REFS = []
for _e in _entries:
    if "reference" not in _e:
        continue
    _r = Path(_e["reference"])
    _r = _r if _r.is_absolute() else Path(_manifest).parent / _r
    if _r.is_file():
        VAL_REFS.append(_r)


rule validate:
    input:
        outputs=VAL_INPUTS,
        phased_stage=[f for b in VAL_PHASED_STAGE.values() for f in (b, f"{b}.csi")],
        references=VAL_REFS,
        manifest=[_manifest] if _manifest and Path(_manifest).is_file() else [],
    output:
        VAL_DIR / "status.txt",
    params:
        manifest=_manifest or "",
        results=RESULTS,
        register=Path(workflow.basedir).parent / "docs" / "divergences.md",
        outdir=VAL_DIR,
        analyses=json.dumps(config["analyses"]),
        phased_stage=json.dumps({c: str(b) for c, b in VAL_PHASED_STAGE.items()}),
        script=Path(workflow.basedir) / "scripts" / "validation_run.py",
    log:
        RESULTS / "logs" / "validate.log",
    conda:
        "../envs/cli-genomics.yaml"  # bcftools, for switch_error
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "validate.tsv"
    shell:
        "python {params.script:q} $([ -n {params.manifest:q} ] && echo --manifest {params.manifest:q}) "
        "--results {params.results:q} --register {params.register:q} --outdir {params.outdir:q} "
        "--status {output:q} --analyses {params.analyses:q} --phased-stage {params.phased_stage:q} 2>&1 | tee {log:q}"
