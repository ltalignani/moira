# Structure: PCA and local PCA (more analyses follow in later tickets).
from moira import localpca as moira_localpca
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


# ---- Local PCA (lostruct) -------------------------------------------------------------
LOSTRUCT_COMMIT = "93ad59309151e44d2d3d0d7748cdc92f6121f564"
LPCA_DIR = RESULTS / "structure" / "localpca"
LPCA_SCRIPT = Path(workflow.basedir) / "scripts" / "structure_localpca.py"
_lpca = moira_localpca.settings(config)
LPCA_RLIB = Path(_lpca.get("r_library") or SCRATCH / "R") / f"lostruct-{LOSTRUCT_COMMIT[:12]}"

if "localpca" in config["analyses"]:
    try:
        moira_localpca.validate(config)
    except moira_config.ConfigError as exc:
        raise WorkflowError(str(exc))
    LPCA_CHROMS = moira_localpca.selected_chromosomes(config)
    LPCA_FIGURES = [LPCA_DIR / "figures" / f"localpca_{w}_{c}.{e}"
                    for c in LPCA_CHROMS for w in moira_localpca.FIGURES for e in _FIG_FORMATS]
    TARGETS += [LPCA_DIR / "localpca_mds.tsv", LPCA_DIR / "localpca_outlier_regions.tsv", *LPCA_FIGURES]
else:
    LPCA_CHROMS, LPCA_FIGURES = [], []


rule structure_localpca_install:
    output:
        LPCA_RLIB / ".installed",
    params:
        commit=LOSTRUCT_COMMIT,
        lib=LPCA_RLIB,
        script=Path(workflow.basedir) / "scripts" / "structure_localpca_install.sh",
    log:
        RESULTS / "logs" / "structure_localpca_install.log",
    conda:
        "../envs/r-lostruct.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 2000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "structure_localpca_install.tsv"
    shell:
        "bash {params.script:q} {params.commit} {params.lib:q} {output:q} > {log:q} 2>&1"


rule structure_localpca_genotypes:
    input:
        zarr=STAGES / "profile" / _lpca["profile"] / "{chrom}.zarr",
    output:
        temp(SCRATCH / "localpca" / "{chrom}.genotypes.tsv.gz"),
    params:
        script=LPCA_SCRIPT,
    log:
        RESULTS / "logs" / "structure_localpca_genotypes" / "{chrom}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "structure_localpca_genotypes" / "{chrom}.tsv"
    shell:
        "python {params.script:q} genotypes --zarr {input.zarr:q} --out {output:q} 2> {log:q}"


rule structure_localpca_run:
    input:
        genotypes=SCRATCH / "localpca" / "{chrom}.genotypes.tsv.gz",
        lostruct=LPCA_RLIB / ".installed",
    output:
        LPCA_DIR / "chromosomes" / "{chrom}.mds.tsv",
    params:
        script=Path(workflow.basedir) / "scripts" / "structure_localpca.R",
        lib=LPCA_RLIB,
        window=_lpca["window_snps"],
        npc=_lpca["npc"],
        nmds=_lpca["nmds"],
        prop=_lpca["corner_prop"],
        ncorners=_lpca["n_corners"],
    log:
        RESULTS / "logs" / "structure_localpca_run" / "{chrom}.log",
    conda:
        "../envs/r-lostruct.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 8000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "structure_localpca_run" / "{chrom}.tsv"
    shell:
        "Rscript {params.script:q} --lib {params.lib:q} --genotypes {input.genotypes:q} "
        "--chrom {wildcards.chrom} --out {output:q} --window {params.window} --npc {params.npc} "
        "--nmds {params.nmds} --prop {params.prop} --ncorners {params.ncorners} 2> {log:q}"


rule structure_localpca_gather:
    input:
        expand(LPCA_DIR / "chromosomes" / "{chrom}.mds.tsv", chrom=LPCA_CHROMS),
    output:
        mds=LPCA_DIR / "localpca_mds.tsv",
        regions=LPCA_DIR / "localpca_outlier_regions.tsv",
    params:
        script=LPCA_SCRIPT,
    log:
        RESULTS / "logs" / "structure_localpca_gather.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 2000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "structure_localpca_gather.tsv"
    shell:
        "python {params.script:q} gather --mds {input:q} --out-mds {output.mds:q} "
        "--out-regions {output.regions:q} 2> {log:q}"


rule structure_localpca_figures:
    input:
        LPCA_DIR / "localpca_mds.tsv",
    output:
        LPCA_FIGURES,
    params:
        cfg=cfg_json("figures"),
        script=LPCA_SCRIPT,
        figdir=LPCA_DIR / "figures",
        chroms=LPCA_CHROMS,
    log:
        RESULTS / "logs" / "structure_localpca_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
    benchmark:
        RESULTS / "benchmarks" / "structure_localpca_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --mds {input:q} "
        "--figdir {params.figdir:q} --chroms {params.chroms} 2> {log:q}"
