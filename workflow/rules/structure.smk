# Structure: PCA, local PCA and ADMIXTURE (more analyses follow in later tickets).
from moira import admixture as moira_admixture
from moira.analyses import CONDA_TOOLS
from moira import localpca as moira_localpca
from moira.plots import localpca as moira_localpca_plots
from moira import pca as moira_pca
from moira import karyotyping as moira_karyotyping
from moira.plots import karyotyping as moira_karyotyping_plots
from moira.resources import attempt_mem

PCA_DIR = RESULTS / "structure" / "pca"
PCA_SCRIPT = Path(workflow.basedir) / "scripts" / "structure_pca.py"
PCA_FIGURES = figure_files(PCA_DIR / "figures", ["pca_scree", "pca_pc1_pc2", "pca_pc3_pc4"])

if enable_analysis("pca", moira_pca):
    PCA_CHROMS = moira_pca.ANALYSIS.chromosomes(config)
    PCA_PROFILE = moira_pca.ANALYSIS.settings(config)["profile"]
    TARGETS += [PCA_DIR / "pca_coords.tsv", *PCA_FIGURES]
    dashboard_entry("pca", "PCA", PCA_FIGURES,
                    [PCA_DIR / f"pca_{t}.tsv" for t in ("coords", "variance", "loadings")],
                    moira_pca.ANALYSIS.settings(config), ["scikit-allel2-version"])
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
        cfg=cfg_json("params", "regions", "genome", "input", analysis="pca"),
        chroms=PCA_CHROMS,
        script=PCA_SCRIPT,
        outdir=PCA_DIR,
    log:
        RESULTS / "logs" / "structure_pca_run.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(8000),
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
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "structure_pca_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --outdir {params.outdir:q} "
        "--colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"


# ---- Inversion karyotyping (optional module) ------------------------------------------
# One PCA per declared inversion, inside its region, and PC1 split in 3 classes
# (k-means, k=3); the per-sample karyotype table gathers every inversion.
KARYO_DIR = RESULTS / "structure" / "karyotyping"
KARYO_SCRIPT = Path(workflow.basedir) / "scripts" / "structure_karyotyping.py"
KARYO_TABLE = KARYO_DIR / "karyotypes.tsv"
KARYO_SETTINGS = moira_karyotyping.ANALYSIS.settings(config)
KARYO_INVERSIONS = {}  # inversion name -> chromosome


def karyotyping_dir(name):
    """Results of one inversion (`name` may be the {inversion} wildcard)."""
    return KARYO_DIR / "inversions" / str(name)


def karyotyping_figures(name):
    return figure_files(KARYO_DIR / "figures", [f"karyotyping_{w}_{name}" for w in moira_karyotyping_plots.FIGURES])


if enable_analysis("karyotyping", moira_karyotyping):
    KARYO_INVERSIONS = {inv["name"]: inv["chrom"] for inv in config.get("inversions") or []}
    if KARYO_INVERSIONS:
        KARYO_FIGURES = [f for n in KARYO_INVERSIONS for f in karyotyping_figures(n)]
        TARGETS += [KARYO_TABLE, *KARYO_FIGURES]
        dashboard_entry("karyotyping", "Inversion karyotyping", KARYO_FIGURES,
                        [KARYO_TABLE, *(karyotyping_dir(n) / "pca_variance.tsv" for n in KARYO_INVERSIONS)],
                        KARYO_SETTINGS)
    else:
        warn("karyotyping: no inversion declared (inversions); nothing to karyotype")
KARYO_WILDCARD = "|".join(re.escape(n) for n in KARYO_INVERSIONS) or "(?!)"  # (?!): matches nothing


rule structure_karyotyping_run:
    input:
        zarr=lambda wc: STAGES / "profile" / KARYO_SETTINGS["profile"] / f"{KARYO_INVERSIONS[wc.inversion]}.zarr",
        samples=CHECK_DIR / "samples.tsv",
    output:
        table=karyotyping_dir("{inversion}") / "karyotypes.tsv",
        variance=karyotyping_dir("{inversion}") / "pca_variance.tsv",
    wildcard_constraints:
        inversion=KARYO_WILDCARD,
    params:
        cfg=cfg_json("params", "inversions", analysis="karyotyping"),
        script=KARYO_SCRIPT,
        outdir=lambda wc: karyotyping_dir(wc.inversion),
    log:
        RESULTS / "logs" / "structure_karyotyping_run" / "{inversion}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "structure_karyotyping_run" / "{inversion}.tsv"
    shell:
        "python {params.script:q} run --config-json {params.cfg:q} --inversion {wildcards.inversion:q} "
        "--zarr {input.zarr:q} --samples {input.samples:q} --outdir {params.outdir:q} 2> {log:q}"


rule structure_karyotyping_table:
    input:
        lambda wc: [karyotyping_dir(n) / "karyotypes.tsv" for n in KARYO_INVERSIONS],
    output:
        KARYO_TABLE,
    params:
        script=STAGE_SCRIPT,
    log:
        RESULTS / "logs" / "structure_karyotyping_table.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "structure_karyotyping_table.tsv"
    shell:
        "python {params.script:q} concat --parts {input:q} --out {output:q} 2> {log:q}"


rule structure_karyotyping_figures:
    input:
        table=karyotyping_dir("{inversion}") / "karyotypes.tsv",
        variance=karyotyping_dir("{inversion}") / "pca_variance.tsv",
        colors=FIG_DIR / "colors.tsv",
    output:
        karyotyping_figures("{inversion}"),
    wildcard_constraints:
        inversion=KARYO_WILDCARD,
    params:
        cfg=cfg_json("figures"),
        script=KARYO_SCRIPT,
        outdir=lambda wc: karyotyping_dir(wc.inversion),
        figdir=KARYO_DIR / "figures",
    log:
        RESULTS / "logs" / "structure_karyotyping_figures" / "{inversion}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "structure_karyotyping_figures" / "{inversion}.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --inversion {wildcards.inversion:q} "
        "--outdir {params.outdir:q} --colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"


# ---- Local PCA (lostruct) -------------------------------------------------------------
LOSTRUCT_COMMIT = "93ad59309151e44d2d3d0d7748cdc92f6121f564"
LPCA_DIR = RESULTS / "structure" / "localpca"
LPCA_SCRIPT = Path(workflow.basedir) / "scripts" / "structure_localpca.py"
_lpca = moira_localpca.ANALYSIS.settings(config)
LPCA_RLIB = Path(_lpca.get("r_library") or SCRATCH / "R") / f"lostruct-{LOSTRUCT_COMMIT[:12]}"

if enable_analysis("localpca", moira_localpca):
    LPCA_CHROMS = moira_localpca.ANALYSIS.chromosomes(config)
    LPCA_FIGURES = figure_files(LPCA_DIR / "figures", [f"localpca_{w}_{c}" for c in LPCA_CHROMS
                                                        for w in moira_localpca_plots.FIGURES])
    TARGETS += [LPCA_DIR / "localpca_mds.tsv", LPCA_DIR / "localpca_outlier_regions.tsv", *LPCA_FIGURES]
    dashboard_entry("localpca", "Local PCA (lostruct)", LPCA_FIGURES,
                    [LPCA_DIR / "localpca_mds.tsv", LPCA_DIR / "localpca_outlier_regions.tsv"], _lpca)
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
        mem_mb=attempt_mem(2000),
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
        mem_mb=attempt_mem(4000),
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
        mem_mb=attempt_mem(8000),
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
        mem_mb=attempt_mem(2000),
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
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "structure_localpca_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --mds {input:q} "
        "--figdir {params.figdir:q} --chroms {params.chroms} 2> {log:q}"


# ---- ADMIXTURE (external binary) ------------------------------------------------------------
ADM_DIR = RESULTS / "structure" / "admixture"
ADM_WORK = SCRATCH / "admixture"
ADM_SCRIPT = Path(workflow.basedir) / "scripts" / "structure_admixture.py"
# tools.admixture names a binary (ADMIXTURE 1.3, or any compatible launcher); without it,
# OpenADMIXTURE from bioconda runs in its own environment.
ADM_BINARY = (config.get("tools") or {}).get("admixture")
ADM_ENV = "../envs/python-popgen.yaml" if ADM_BINARY else f"../envs/{CONDA_TOOLS['admixture']}.yaml"
ADM_BINARY = ADM_BINARY or CONDA_TOOLS["admixture"]
_adm = moira_admixture.ANALYSIS.settings(config)
# Each run is retried (memory grows per attempt); a run that still fails on its last
# attempt is recorded as failed instead of stopping the gather step. The retry count
# is set on the rule so the run knows which attempt is its last.
ADM_RETRIES = _adm["retries"]

if enable_analysis("admixture", moira_admixture):
    ADM_CHROMS = moira_admixture.ANALYSIS.chromosomes(config)
    ADM_RUNS = moira_admixture.runs(config)
    ADM_KS = list(range(_adm["k_min"], _adm["k_max"] + 1))
    ADM_FIGURES = figure_files(ADM_DIR / "figures", ["admixture_cv_error", "admixture_cv_delta",
                                                     *(f"admixture_q_K{k}" for k in ADM_KS)])
    TARGETS += [ADM_DIR / "admixture_cv.tsv", *ADM_FIGURES]
    dashboard_entry("admixture", "ADMIXTURE", ADM_FIGURES,
                    [ADM_DIR / "admixture_cv.tsv", *(ADM_DIR / f"admixture_Q_K{k}.tsv" for k in ADM_KS)],
                    _adm, ["derived-seeds"])
    if "pong" in config["analyses"]:  # optional module; the config check requires admixture
        _pong_figures = figure_files(ADM_DIR / "figures", ["admixture_q_aligned"])
        TARGETS += [ADM_DIR / "admixture_pong_alignment.tsv", *_pong_figures]
        dashboard_entry("pong", "ADMIXTURE runs aligned across K (pong)", _pong_figures,
                        [ADM_DIR / "admixture_pong_alignment.tsv"],
                        notes=["pong's interactive page is not saved by pong; to open it, run from "
                               "structure/admixture/pong/inputs: pong -m filemap.txt -i ind2pop.txt "
                               "-n pop_names.txt -o pong_page -f -g"])
else:
    ADM_CHROMS, ADM_RUNS, ADM_KS, ADM_FIGURES = [], [], [], []


rule structure_admixture_prepare:
    input:
        bcf=expand(STAGES / "profile" / _adm["profile"] / "{chrom}.bcf", chrom=ADM_CHROMS),
        csi=expand(STAGES / "profile" / _adm["profile"] / "{chrom}.bcf.csi", chrom=ADM_CHROMS),
    output:
        multiext(str(ADM_WORK / "all"), ".bed", ".bim", ".fam"),
    params:
        cfg=cfg_json("params", "regions", "genome", analysis="admixture"),
        script=ADM_SCRIPT,
        prefix=ADM_WORK / "all",
    log:
        RESULTS / "logs" / "structure_admixture_prepare.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "structure_admixture_prepare.tsv"
    shell:
        "python {params.script:q} prepare --config-json {params.cfg:q} --bcfs {input.bcf:q} "
        "--prefix {params.prefix:q} 2> {log:q}"


rule structure_admixture_subset:
    input:
        multiext(str(ADM_WORK / "all"), ".bed", ".bim", ".fam"),
    output:
        multiext(str(ADM_WORK / "subsets" / "F{subset}"), ".bed", ".bim", ".fam"),
    params:
        cfg=cfg_json("params", "seed", analysis="admixture"),
        script=ADM_SCRIPT,
        prefix=ADM_WORK / "all",
        out=lambda wc: ADM_WORK / "subsets" / f"F{wc.subset}",
    wildcard_constraints:
        subset=r"\d+",
    log:
        RESULTS / "logs" / "structure_admixture_subset" / "F{subset}.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "structure_admixture_subset" / "F{subset}.tsv"
    shell:
        "python {params.script:q} subset --config-json {params.cfg:q} --prefix {params.prefix:q} "
        "--subset {wildcards.subset} --out {params.out:q} 2> {log:q}"


rule structure_admixture_run:
    input:
        multiext(str(ADM_WORK / "subsets" / "F{subset}"), ".bed", ".bim", ".fam"),
    output:
        ADM_DIR / "runs" / "F{subset}" / "K{k}" / "r{replicate}" / "status.json",
    params:
        cfg=cfg_json("seed"),
        script=ADM_SCRIPT,
        binary=ADM_BINARY,
        bed=lambda wc: ADM_WORK / "subsets" / f"F{wc.subset}.bed",
        outdir=lambda wc: moira_admixture.run_dir(ADM_DIR / "runs", wc.subset, wc.k, wc.replicate),
        max_attempts=ADM_RETRIES + 1,
    wildcard_constraints:
        subset=r"\d+",
        k=r"\d+",
        replicate=r"\d+",
    log:
        RESULTS / "logs" / "structure_admixture_run" / "F{subset}_K{k}_r{replicate}.log",
    retries: ADM_RETRIES
    conda:
        ADM_ENV
    threads: 4
    resources:
        mem_mb=attempt_mem(4000),
        attempt=lambda wc, attempt: attempt,
    benchmark:
        RESULTS / "benchmarks" / "structure_admixture_run" / "F{subset}_K{k}_r{replicate}.tsv"
    shell:
        "python {params.script:q} run --config-json {params.cfg:q} --binary {params.binary:q} "
        "--bed {params.bed:q} --subset {wildcards.subset} --k {wildcards.k} "
        "--replicate {wildcards.replicate} --threads {threads} --outdir {params.outdir:q} "
        "--attempt {resources.attempt} --max-attempts {params.max_attempts} 2> {log:q}"


rule structure_admixture_gather:
    input:
        runs=[moira_admixture.run_dir(ADM_DIR / "runs", f, k, r) / "status.json" for f, k, r in ADM_RUNS],
        samples=CHECK_DIR / "samples.tsv",
    output:
        cv=ADM_DIR / "admixture_cv.tsv",
        q=[ADM_DIR / f"admixture_Q_K{k}.tsv" for k in ADM_KS],
    params:
        cfg=cfg_json("params", analysis="admixture"),
        script=ADM_SCRIPT,
        rundir=ADM_DIR / "runs",
        outdir=ADM_DIR,
    log:
        RESULTS / "logs" / "structure_admixture_gather.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "structure_admixture_gather.tsv"
    shell:
        "python {params.script:q} gather --config-json {params.cfg:q} --rundir {params.rundir:q} "
        "--samples {input.samples:q} --outdir {params.outdir:q} 2>&1 | tee {log:q}"


rule structure_admixture_figures:
    input:
        cv=ADM_DIR / "admixture_cv.tsv",
        q=[ADM_DIR / f"admixture_Q_K{k}.tsv" for k in ADM_KS],
        colors=FIG_DIR / "colors.tsv",
    output:
        ADM_FIGURES,
    params:
        cfg=cfg_json("params", "figures", analysis="admixture"),
        script=ADM_SCRIPT,
        outdir=ADM_DIR,
        figdir=ADM_DIR / "figures",
    log:
        RESULTS / "logs" / "structure_admixture_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "structure_admixture_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --outdir {params.outdir:q} "
        "--colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"


# ---- pong (optional module, enabled in `analyses`) ---------------------------------------------------
# pong aligns the runs headless; its inputs stay beside its outputs so that its
# interactive page can be opened later with the same files (see README).
ADM_PONG = ADM_DIR / "pong"
ADM_PONG_INPUTS = [ADM_PONG / "inputs" / f for f in ("filemap.txt", "ind2pop.txt", "pop_names.txt")]


rule structure_admixture_pong_inputs:
    input:
        cv=ADM_DIR / "admixture_cv.tsv",
        samples=CHECK_DIR / "samples.tsv",
        colors=FIG_DIR / "colors.tsv",
    output:
        ADM_PONG_INPUTS,
    params:
        script=ADM_SCRIPT,
        rundir=ADM_DIR / "runs",
        outdir=ADM_PONG / "inputs",
    log:
        RESULTS / "logs" / "structure_admixture_pong_inputs.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "structure_admixture_pong_inputs.tsv"
    shell:
        "python {params.script:q} pong-prepare --cv {input.cv:q} --rundir {params.rundir:q} "
        "--samples {input.samples:q} --colors {input.colors:q} --outdir {params.outdir:q} 2> {log:q}"


rule structure_admixture_pong:
    input:
        ADM_PONG_INPUTS,
    output:
        summary=ADM_PONG / "output" / "result_summary.txt",
        per_k=ADM_PONG / "output" / "best_alignment_per_K.txt",
    params:
        outdir=ADM_PONG / "output",
    log:
        RESULTS / "logs" / "structure_admixture_pong.log",
    conda:
        "../envs/pong.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "structure_admixture_pong.tsv"
    shell:
        # no server, greedy fallback instead of an interactive prompt, overwrite, verbose
        # (the verbose mode writes the alignment files)
        "pong -m {input[0]:q} -i {input[1]:q} -n {input[2]:q} -o {params.outdir:q} "
        "--disable_server -f -g -v < /dev/null > {log:q} 2>&1"


rule structure_admixture_pong_alignment:
    input:
        per_k=ADM_PONG / "output" / "best_alignment_per_K.txt",
        q=[ADM_DIR / f"admixture_Q_K{k}.tsv" for k in ADM_KS],
    output:
        ADM_DIR / "admixture_pong_alignment.tsv",
    params:
        cfg=cfg_json("params", analysis="admixture"),
        script=ADM_SCRIPT,
        outdir=ADM_DIR,
        pong_dir=ADM_PONG / "output",
    log:
        RESULTS / "logs" / "structure_admixture_pong_alignment.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "structure_admixture_pong_alignment.tsv"
    shell:
        "python {params.script:q} pong-align --config-json {params.cfg:q} --outdir {params.outdir:q} "
        "--pong-dir {params.pong_dir:q} --out {output:q} 2> {log:q}"


rule structure_admixture_pong_figures:
    input:
        alignment=ADM_DIR / "admixture_pong_alignment.tsv",
        colors=FIG_DIR / "colors.tsv",
    output:
        figure_files(ADM_DIR / "figures", ["admixture_q_aligned"]),
    params:
        cfg=cfg_json("params", "figures", analysis="admixture"),
        script=ADM_SCRIPT,
        outdir=ADM_DIR,
        figdir=ADM_DIR / "figures",
    log:
        RESULTS / "logs" / "structure_admixture_pong_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "structure_admixture_pong_figures.tsv"
    shell:
        "python {params.script:q} pong-plot --config-json {params.cfg:q} --outdir {params.outdir:q} "
        "--alignment {input.alignment:q} --colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"
