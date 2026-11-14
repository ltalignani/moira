# Structure: PCA (more analyses follow in later tickets).
from moira import pca as moira_pca

PCA_DIR = RESULTS / "structure" / "pca"
PCA_SCRIPT = Path(workflow.basedir) / "scripts" / "structure_pca.py"
_FIG_FORMATS = (config.get("figures") or {}).get("formats", ["png", "pdf"]) + ["csv"]
PCA_FIGURES = [PCA_DIR / "figures" / f"{n}.{e}"
               for n in ("pca_scree", "pca_pc1_pc2", "pca_pc3_pc4") for e in _FIG_FORMATS]

if "pca" in config["analyses"]:
    try:
        moira_pca.validate(config)
    except moira_config.ConfigError as exc:
        raise WorkflowError(str(exc))
    PCA_CHROMS = moira_pca.selected_chromosomes(config)
    PCA_PROFILE = moira_pca.settings(config)["profile"]
    TARGETS += [PCA_DIR / "pca_coords.tsv", *PCA_FIGURES]
else:
    PCA_CHROMS, PCA_PROFILE = [], "pca"


rule structure_pca_run:
    input:
        zarr=expand(STAGES / "profile" / PCA_PROFILE / "{chrom}.zarr", chrom=PCA_CHROMS),
        samples=CHECK_DIR / "samples.tsv",
    output:
        coords=PCA_DIR / "pca_coords.tsv",
        loadings=PCA_DIR / "pca_loadings.tsv",
        variance=PCA_DIR / "pca_variance.tsv",
    params:
        cfg=cfg_json("params", "regions", "genome", "input"),
        chroms=PCA_CHROMS,
        script=PCA_SCRIPT,
        outdir=PCA_DIR,
    log:
        RESULTS / "logs" / "structure_pca_run.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 8000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "structure_pca_run.tsv"
    shell:
        "python {params.script:q} run --config-json {params.cfg:q} --chroms {params.chroms} "
        "--zarrs {input.zarr:q} --samples {input.samples:q} --outdir {params.outdir:q} 2> {log:q}"


rule structure_pca_figures:
    input:
        coords=PCA_DIR / "pca_coords.tsv",
        variance=PCA_DIR / "pca_variance.tsv",
        colors=FIG_DIR / "colors.tsv",
    output:
        PCA_FIGURES,
    params:
        cfg=cfg_json("figures", "input"),
        script=PCA_SCRIPT,
        outdir=PCA_DIR,
        figdir=PCA_DIR / "figures",
    log:
        RESULTS / "logs" / "structure_pca_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "structure_pca_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --outdir {params.outdir:q} "
        "--colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"
