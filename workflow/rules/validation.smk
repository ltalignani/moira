# `snakemake validate`: compare Moira outputs with the references of the manifest.
# The report (validation/report.tsv) is always written; the target fails only
# when a class A check fails.
import yaml

VAL_DIR = RESULTS / "validation"
_manifest = (config.get("validation") or {}).get("manifest")
_entries = []
if _manifest and Path(_manifest).is_file():
    _entries = (yaml.safe_load(Path(_manifest).read_text()) or {}).get("references") or []
_entries = [e for e in _entries if isinstance(e, dict)]  # malformed entries are reported by the script
VAL_INPUTS = [RESULTS / e["output"] for e in _entries
              if "output" in e and e.get("analysis") in config["analyses"]]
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
        script=Path(workflow.basedir) / "scripts" / "validation_run.py",
    log:
        RESULTS / "logs" / "validate.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 2000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "validate.tsv"
    shell:
        "python {params.script:q} $([ -n {params.manifest:q} ] && echo --manifest {params.manifest:q}) "
        "--results {params.results:q} --register {params.register:q} --outdir {params.outdir:q} "
        "--status {output:q} --analyses {params.analyses:q} 2>&1 | tee {log:q}"
