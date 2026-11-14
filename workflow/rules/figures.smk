# Shared figure foundations: one group-to-colour mapping per dataset, written once.
FIG_DIR = RESULTS / "figures"


rule figures_colors:
    input:
        report=CHECK_DIR / "report.json",
        samples=CHECK_DIR / "samples.tsv",
    output:
        FIG_DIR / "colors.tsv",
    params:
        cfg=lambda wc: json.dumps(config),
        script=Path(workflow.basedir) / "scripts" / "figures_colors.py",
    log:
        RESULTS / "logs" / "figures_colors.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    shell:
        "python {params.script:q} colors --config-json {params.cfg:q} --samples {input.samples:q} "
        "--out {output:q} 2> {log:q}"
