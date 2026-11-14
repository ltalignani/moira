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
