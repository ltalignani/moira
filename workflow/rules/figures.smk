# Shared figure foundations: one group-to-colour mapping per dataset, written once.
from moira.resources import attempt_mem

FIG_DIR = RESULTS / "figures"
# every figure is saved in the configured formats plus its data table (csv)
FIG_FORMATS = (config.get("figures") or {}).get("formats", ["png", "pdf"]) + ["csv"]


def figure_files(figdir, names):
    """The files of the figures `names` saved in `figdir`."""
    return [Path(figdir) / f"{n}.{e}" for n in names for e in FIG_FORMATS]


rule figures_colors:
    input:
        report=CHECK_DIR / "report.json",
        samples=CHECK_DIR / "samples.tsv",
    output:
        FIG_DIR / "colors.tsv",
    params:
        cfg=cfg_json("figures"),
        script=Path(workflow.basedir) / "scripts" / "figures_colors.py",
    log:
        RESULTS / "logs" / "figures_colors.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    benchmark:
        RESULTS / "benchmarks" / "figures_colors.tsv"
    resources:
        mem_mb=attempt_mem(2000),
    shell:
        "python {params.script:q} colors --config-json {params.cfg:q} --samples {input.samples:q} "
        "--out {output:q} 2> {log:q}"
