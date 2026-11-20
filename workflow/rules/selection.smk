# Selection: H12 per group in fixed SNP windows (phased haplotypes); XP-EHH (phased haplotypes),
# windowed Fst/Dxy per contrast; BayPass with one shared Omega; the selection annotation module
# (outliers, nearest genes from snpEff, gene lists).
from moira import h12 as moira_h12
from moira.figures import figure_name
from moira.resources import attempt_mem

H12_DIR = RESULTS / "selection" / "h12"
H12_SCRIPT = Path(workflow.basedir) / "scripts" / "selection_h12.py"
_h12 = moira_h12.ANALYSIS.settings(config)
H12_MASKED = use_mask(config, "h12")
H12_GROUPS, H12_CHROMS, H12_FIGURES = [], [], []

if enable_analysis("h12", moira_h12):
    _hap = haplotype_inputs("h12", moira_h12.ANALYSIS.chromosomes(config))
    H12_GROUPS, H12_CHROMS = (_hap.groups if _hap.chroms else []), _hap.chroms
    if HAPLOTYPE_SOURCE and not _hap.groups:
        warn("h12: no group reaches the minimum group size; no H12 computed")
    H12_FIGURES = figure_files(H12_DIR / "figures", [figure_name("h12", "scan", g) for g in H12_GROUPS])
    TARGETS += [*(H12_DIR / f"{g}.h12.tsv" for g in H12_GROUPS), *H12_FIGURES]
    dashboard_entry("h12", "H12 (Garud) in fixed SNP windows", H12_FIGURES,
                    [*(H12_DIR / f"{g}.h12.tsv" for g in H12_GROUPS), *_hap.tables], _h12,
                    ["h12-site-filter", "scikit-allel2-version"], _hap.notes)


rule selection_h12_scan:
    input:
        bcf=lambda wc: h12_bcf(wc.group, wc.chrom, H12_MASKED),
        reconciliation=lambda wc: reconciliation_input(wc.chrom),
    output:
        H12_DIR / "chromosomes" / "{group}" / "{chrom}.tsv",
    params:
        cfg=cfg_json("params", "regions", analysis="h12"),
        script=H12_SCRIPT,
        reconciliation=lambda wc: reconciliation_option(wc.chrom),
    log:
        RESULTS / "logs" / "selection_h12_scan" / "{group}.{chrom}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "selection_h12_scan" / "{group}.{chrom}.tsv"
    shell:
        "python {params.script:q} scan --config-json {params.cfg:q} --group {wildcards.group} "
        "--chrom {wildcards.chrom} --bcf {input.bcf:q} {params.reconciliation} --out {output:q} 2> {log:q}"


rule selection_h12_gather:
    input:
        lambda wc: [H12_DIR / "chromosomes" / wc.group / f"{c}.tsv" for c in H12_CHROMS],
    output:
        H12_DIR / "{group}.h12.tsv",
    params:
        script=H12_SCRIPT,
    log:
        RESULTS / "logs" / "selection_h12_gather" / "{group}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "selection_h12_gather" / "{group}.tsv"
    shell:
        "python {params.script:q} gather --parts {input:q} --out {output:q} 2> {log:q}"


rule selection_h12_figures:
    input:
        tables=[H12_DIR / f"{g}.h12.tsv" for g in H12_GROUPS],
        colors=FIG_DIR / "colors.tsv",
    output:
        H12_FIGURES,
    params:
        cfg=cfg_json("params", "figures", "input", "genome", analysis="h12"),
        script=H12_SCRIPT,
        groups=H12_GROUPS,
        figdir=H12_DIR / "figures",
    log:
        RESULTS / "logs" / "selection_h12_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "selection_h12_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --groups {params.groups:q} "
        "--tables {input.tables:q} --colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"


# ---- XP-EHH (phased data) and windowed Fst/Dxy, every contrast once ------------------------------
from moira import windowed_fst_dxy as moira_windowed
from moira import xpehh as moira_xpehh


def scan_contrasts(name, groups=None):
    """Contrasts between groups reaching the minimum size (or between `groups`),
    each once (A before B)."""
    if groups is None:
        policy = moira_groups.group_policy(name, GROUPS, config["min_group_size"])
        groups = [g for g in GROUPS if policy[g] != "skip"]
    kept = moira_groups.symmetric_contrasts(CONTRASTS, groups)
    if not kept:
        warn(f"{name}: fewer than 2 groups reach the minimum group size; nothing computed")
    return kept


XPEHH_DIR = RESULTS / "selection" / "xpehh"
XPEHH_SCRIPT = Path(workflow.basedir) / "scripts" / "selection_xpehh.py"
_xpehh = moira_xpehh.ANALYSIS.settings(config)
XPEHH_CONTRASTS, XPEHH_CHROMS, XPEHH_FIGURES = [], [], []

if enable_analysis("xpehh", moira_xpehh):
    _hap = haplotype_inputs("xpehh", moira_xpehh.ANALYSIS.chromosomes(config))
    XPEHH_CHROMS = _hap.chroms
    if HAPLOTYPE_SOURCE and XPEHH_CHROMS:
        XPEHH_CONTRASTS = scan_contrasts("xpehh", _hap.groups)
    XPEHH_FIGURES = figure_files(XPEHH_DIR / "figures",
                                 [figure_name("xpehh", "scan", c) for c in XPEHH_CONTRASTS])
    TARGETS += [*(XPEHH_DIR / f"{c}.xpehh.tsv" for c in XPEHH_CONTRASTS), *XPEHH_FIGURES]
    dashboard_entry("xpehh", "XP-EHH (standardised over the genome)", XPEHH_FIGURES,
                    [*(XPEHH_DIR / f"{c}.xpehh.tsv" for c in XPEHH_CONTRASTS), *_hap.tables], _xpehh,
                    ["xpehh-standardization", "scikit-allel2-version"],
                    [*_hap.notes,
                     "A_vs_B: A is the first group in alphabetical order; XP-EHH > 0 means longer haplotypes in A"])

WINDOWED_DIR = RESULTS / "selection" / "windowed_fst_dxy"
WINDOWED_SCRIPT = Path(workflow.basedir) / "scripts" / "selection_windowed_fst_dxy.py"
_windowed = moira_windowed.ANALYSIS.settings(config)
WINDOWED_CONTRASTS, WINDOWED_CHROMS, WINDOWED_FIGURES = [], [], []

if enable_analysis("windowed_fst_dxy", moira_windowed):
    WINDOWED_CONTRASTS = scan_contrasts("windowed_fst_dxy")
    WINDOWED_CHROMS = moira_windowed.ANALYSIS.chromosomes(config)
    WINDOWED_FIGURES = figure_files(WINDOWED_DIR / "figures",
                                    [figure_name("windowed_fst_dxy", k, c) for c in WINDOWED_CONTRASTS
                                     for k in ("fst", "dxy")])
    TARGETS += [*(WINDOWED_DIR / f"{c}.windowed_fst_dxy.tsv" for c in WINDOWED_CONTRASTS), *WINDOWED_FIGURES]
    dashboard_entry("windowed_fst_dxy", "Hudson Fst and Dxy in windows of SNPs", WINDOWED_FIGURES,
                    [WINDOWED_DIR / f"{c}.windowed_fst_dxy.tsv" for c in WINDOWED_CONTRASTS], _windowed,
                    ["windowed-fst-hudson", "scikit-allel2-version"])


rule selection_xpehh_compute:
    input:
        zarr=lambda wc: haplotype_zarr(_xpehh["profile"], wc.chrom),
        samples=CHECK_DIR / "samples.tsv",
        reconciliation=lambda wc: reconciliation_input(wc.chrom),
    output:
        XPEHH_DIR / "chromosomes" / "{contrast}" / "{chrom}.tsv",
    params:
        cfg=cfg_json("params", "regions", analysis="xpehh"),
        script=XPEHH_SCRIPT,
        reconciliation=lambda wc: reconciliation_option(wc.chrom),
    wildcard_constraints:
        contrast="|".join(re.escape(c) for c in XPEHH_CONTRASTS) or "^$",
    log:
        RESULTS / "logs" / "selection_xpehh_compute" / "{contrast}.{chrom}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(8000),
    benchmark:
        RESULTS / "benchmarks" / "selection_xpehh_compute" / "{contrast}.{chrom}.tsv"
    shell:
        "python {params.script:q} compute --config-json {params.cfg:q} --zarr {input.zarr:q} "
        "--chrom {wildcards.chrom} --samples {input.samples:q} --contrast {wildcards.contrast:q} "
        "{params.reconciliation} --out {output:q} 2> {log:q}"


rule selection_xpehh_gather:
    input:
        lambda wc: [XPEHH_DIR / "chromosomes" / wc.contrast / f"{c}.tsv" for c in XPEHH_CHROMS],
    output:
        XPEHH_DIR / "{contrast}.xpehh.tsv",
    params:
        script=XPEHH_SCRIPT,
    wildcard_constraints:
        contrast="|".join(re.escape(c) for c in XPEHH_CONTRASTS) or "^$",
    log:
        RESULTS / "logs" / "selection_xpehh_gather" / "{contrast}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "selection_xpehh_gather" / "{contrast}.tsv"
    shell:
        "python {params.script:q} gather --contrast {wildcards.contrast:q} --parts {input:q} "
        "--out {output:q} 2> {log:q}"


rule selection_xpehh_figures:
    input:
        tables=[XPEHH_DIR / f"{c}.xpehh.tsv" for c in XPEHH_CONTRASTS],
        colors=FIG_DIR / "colors.tsv",
    output:
        XPEHH_FIGURES,
    params:
        cfg=cfg_json("params", "figures", "input", "genome", analysis="xpehh"),
        script=XPEHH_SCRIPT,
        contrasts=XPEHH_CONTRASTS,
        figdir=XPEHH_DIR / "figures",
    log:
        RESULTS / "logs" / "selection_xpehh_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "selection_xpehh_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --contrasts {params.contrasts:q} "
        "--tables {input.tables:q} --colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"


rule selection_windowed_fst_dxy_compute:
    input:
        zarr=STAGES / "profile" / _windowed["profile"] / "{chrom}.zarr",
        samples=CHECK_DIR / "samples.tsv",
        mask=lambda wc: [p] if (p := mask_path(config, "windowed_fst_dxy", wc.chrom)) else [],
    output:
        WINDOWED_DIR / "chromosomes" / "{contrast}" / "{chrom}.tsv",
    params:
        cfg=cfg_json("params", "regions", "input", "genome", "paths", "dataset", analysis="windowed_fst_dxy"),
        script=WINDOWED_SCRIPT,
    wildcard_constraints:
        contrast="|".join(re.escape(c) for c in WINDOWED_CONTRASTS) or "^$",
    log:
        RESULTS / "logs" / "selection_windowed_fst_dxy_compute" / "{contrast}.{chrom}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(8000),
    benchmark:
        RESULTS / "benchmarks" / "selection_windowed_fst_dxy_compute" / "{contrast}.{chrom}.tsv"
    shell:
        "python {params.script:q} compute --config-json {params.cfg:q} --zarr {input.zarr:q} "
        "--chrom {wildcards.chrom} --samples {input.samples:q} --contrast {wildcards.contrast:q} "
        "--out {output:q} 2> {log:q}"


rule selection_windowed_fst_dxy_gather:
    input:
        lambda wc: [WINDOWED_DIR / "chromosomes" / wc.contrast / f"{c}.tsv" for c in WINDOWED_CHROMS],
    output:
        WINDOWED_DIR / "{contrast}.windowed_fst_dxy.tsv",
    params:
        script=WINDOWED_SCRIPT,
    wildcard_constraints:
        contrast="|".join(re.escape(c) for c in WINDOWED_CONTRASTS) or "^$",
    log:
        RESULTS / "logs" / "selection_windowed_fst_dxy_gather" / "{contrast}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "selection_windowed_fst_dxy_gather" / "{contrast}.tsv"
    shell:
        "python {params.script:q} gather --parts {input:q} --out {output:q} 2> {log:q}"


rule selection_windowed_fst_dxy_figures:
    input:
        tables=[WINDOWED_DIR / f"{c}.windowed_fst_dxy.tsv" for c in WINDOWED_CONTRASTS],
        colors=FIG_DIR / "colors.tsv",
    output:
        WINDOWED_FIGURES,
    params:
        cfg=cfg_json("params", "figures", "input", "genome", analysis="windowed_fst_dxy"),
        script=WINDOWED_SCRIPT,
        contrasts=WINDOWED_CONTRASTS,
        figdir=WINDOWED_DIR / "figures",
    log:
        RESULTS / "logs" / "selection_windowed_fst_dxy_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "selection_windowed_fst_dxy_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --contrasts {params.contrasts:q} "
        "--tables {input.tables:q} --colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"


# ---- BayPass: one Omega shared by every chromosome, slices of SNPs as jobs -----------------------
from moira import baypass as moira_baypass

BAYPASS_DIR = RESULTS / "selection" / "baypass"
BAYPASS_WORK = SCRATCH / "baypass"
BAYPASS_SCRIPT = Path(workflow.basedir) / "scripts" / "selection_baypass.py"
_baypass = moira_baypass.ANALYSIS.settings(config)
BAYPASS_GROUPS, BAYPASS_CONTRASTS, BAYPASS_CHROMS, BAYPASS_FIGURES = [], [], [], []

if enable_analysis("baypass", moira_baypass):
    _policy = moira_groups.group_policy("baypass", GROUPS, config["min_group_size"])
    BAYPASS_GROUPS = [g for g in GROUPS if _policy[g] != "skip"]
    BAYPASS_CHROMS = moira_baypass.ANALYSIS.chromosomes(config)
    if len(BAYPASS_GROUPS) < 2:
        warn("baypass: fewer than 2 groups reach the minimum group size; no BayPass run")
        BAYPASS_GROUPS = []
    else:
        BAYPASS_CONTRASTS = moira_baypass.contrast_matrix(BAYPASS_GROUPS)[0]
        BAYPASS_FIGURES = figure_files(BAYPASS_DIR / "figures", [
            *(figure_name("baypass", "xtx", c) for c in BAYPASS_CHROMS),
            *(figure_name("baypass", "c2", c) for c in BAYPASS_CONTRASTS), figure_name("baypass", "omega")])
        TARGETS += [BAYPASS_DIR / "xtx.tsv", *(BAYPASS_DIR / f"{c}.c2.tsv" for c in BAYPASS_CONTRASTS),
                    *BAYPASS_FIGURES]
    dashboard_entry("baypass", "BayPass (core model, one Omega for every chromosome)", BAYPASS_FIGURES,
                    [BAYPASS_DIR / "omega.tsv", BAYPASS_DIR / "xtx.tsv",
                     *(BAYPASS_DIR / f"{c}.c2.tsv" for c in BAYPASS_CONTRASTS)] if BAYPASS_GROUPS else [],
                    _baypass, ["shared-baypass-covariance", "derived-seeds"])

def baypass_rundir(chrom, k):
    """Work directory of the BayPass run of slice k of a chromosome."""
    return BAYPASS_WORK / "runs" / str(chrom) / f"s{k}"


BAYPASS_INPUTS = {
    "zarr": [STAGES / "profile" / _baypass["profile"] / f"{c}.zarr" for c in BAYPASS_CHROMS],
    "samples": CHECK_DIR / "samples.tsv",
}


rule selection_baypass_omega:
    input:
        **BAYPASS_INPUTS,
    output:
        matrix=BAYPASS_DIR / "omega_mat_omega.out",
        table=BAYPASS_DIR / "omega.tsv",
        contrasts=BAYPASS_DIR / "contrasts.txt",
    params:
        cfg=cfg_json("params", "regions", "inversions", "seed", analysis="baypass"),
        script=BAYPASS_SCRIPT,
        binary=(config.get("tools") or {}).get("baypass", ""),
        groups=BAYPASS_GROUPS,
        chroms=BAYPASS_CHROMS,
        workdir=BAYPASS_WORK / "omega",
    log:
        RESULTS / "logs" / "selection_baypass_omega.log",
    threads: _baypass["threads"]
    resources:
        mem_mb=attempt_mem(8000),
    benchmark:
        RESULTS / "benchmarks" / "selection_baypass_omega.tsv"
    conda:
        "../envs/python-popgen.yaml"
    shell:
        "python {params.script:q} omega --config-json {params.cfg:q} --groups {params.groups:q} "
        "--binary {params.binary:q} --threads {threads} --workdir {params.workdir:q} --zarrs {input.zarr:q} "
        "--chroms {params.chroms} --samples {input.samples:q} --matrix {output.matrix:q} "
        "--table {output.table:q} --contrasts {output.contrasts:q} 2> {log:q}"


checkpoint selection_baypass_split:
    input:
        zarr=STAGES / "profile" / _baypass["profile"] / "{chrom}.zarr",
        samples=CHECK_DIR / "samples.tsv",
    output:
        directory(BAYPASS_WORK / "slices" / "{chrom}"),
    params:
        cfg=cfg_json("params", "regions", analysis="baypass"),
        script=BAYPASS_SCRIPT,
        groups=BAYPASS_GROUPS,
    log:
        RESULTS / "logs" / "selection_baypass_split" / "{chrom}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(8000),
    benchmark:
        RESULTS / "benchmarks" / "selection_baypass_split" / "{chrom}.tsv"
    shell:
        "python {params.script:q} split --config-json {params.cfg:q} --groups {params.groups:q} "
        "--zarr {input.zarr:q} --chrom {wildcards.chrom} --samples {input.samples:q} --outdir {output:q} "
        "2> {log:q}"


rule selection_baypass_run:
    input:
        geno=BAYPASS_WORK / "slices" / "{chrom}" / "s{k}.geno",
        omega=BAYPASS_DIR / "omega_mat_omega.out",
        contrasts=BAYPASS_DIR / "contrasts.txt",
    output:
        xtx=baypass_rundir("{chrom}", "{k}") / "slice_summary_pi_xtx.out",
        c2=baypass_rundir("{chrom}", "{k}") / "slice_summary_contrast.out",
    params:
        cfg=cfg_json("params", "seed", analysis="baypass"),
        script=BAYPASS_SCRIPT,
        binary=(config.get("tools") or {}).get("baypass", ""),
        groups=BAYPASS_GROUPS,
        workdir=lambda wc: baypass_rundir(wc.chrom, wc.k),
    wildcard_constraints:
        k=r"\d+",
    log:
        RESULTS / "logs" / "selection_baypass_run" / "{chrom}.s{k}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: _baypass["threads"]
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "selection_baypass_run" / "{chrom}.s{k}.tsv"
    shell:
        "python {params.script:q} run --config-json {params.cfg:q} --groups {params.groups:q} "
        "--binary {params.binary:q} --threads {threads} --workdir {params.workdir:q} --geno {input.geno:q} "
        "--omega {input.omega:q} --contrasts {input.contrasts:q} --chrom {wildcards.chrom} --slice {wildcards.k} "
        "2> {log:q}"


def baypass_slice_inputs(wildcards):
    """Positions and run outputs of a chromosome's slices, known once its split has run."""
    outdir = Path(checkpoints.selection_baypass_split.get(chrom=wildcards.chrom).output[0])
    ks = sorted(int(p.stem[1:]) for p in outdir.glob("s*.geno"))
    return {"positions": [outdir / f"s{k}.pos" for k in ks],
            "runs": [baypass_rundir(wildcards.chrom, k) / "slice_summary_pi_xtx.out" for k in ks]}


rule selection_baypass_gather_chromosome:
    input:
        unpack(baypass_slice_inputs),
    output:
        xtx=BAYPASS_DIR / "chromosomes" / "{chrom}.xtx.tsv",
        c2=BAYPASS_DIR / "chromosomes" / "{chrom}.c2.tsv",
    params:
        script=BAYPASS_SCRIPT,
        groups=BAYPASS_GROUPS,
    log:
        RESULTS / "logs" / "selection_baypass_gather_chromosome" / "{chrom}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "selection_baypass_gather_chromosome" / "{chrom}.tsv"
    shell:
        "python {params.script:q} gather-chrom --groups {params.groups:q} --chrom {wildcards.chrom} "
        "--positions {input.positions:q} --runs {input.runs:q} --xtx {output.xtx:q} --c2 {output.c2:q} "
        "2> {log:q}"


rule selection_baypass_gather:
    input:
        xtx=[BAYPASS_DIR / "chromosomes" / f"{c}.xtx.tsv" for c in BAYPASS_CHROMS],
        c2=[BAYPASS_DIR / "chromosomes" / f"{c}.c2.tsv" for c in BAYPASS_CHROMS],
    output:
        BAYPASS_DIR / "xtx.tsv",
        [BAYPASS_DIR / f"{c}.c2.tsv" for c in BAYPASS_CONTRASTS],
    params:
        script=BAYPASS_SCRIPT,
        groups=BAYPASS_GROUPS,
        outdir=BAYPASS_DIR,
    log:
        RESULTS / "logs" / "selection_baypass_gather.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "selection_baypass_gather.tsv"
    shell:
        "python {params.script:q} gather --groups {params.groups:q} --xtx {input.xtx:q} --c2 {input.c2:q} "
        "--outdir {params.outdir:q} 2> {log:q}"


rule selection_baypass_figures:
    input:
        xtx=BAYPASS_DIR / "xtx.tsv",
        c2=[BAYPASS_DIR / f"{c}.c2.tsv" for c in BAYPASS_CONTRASTS],
        omega=BAYPASS_DIR / "omega.tsv",
        colors=FIG_DIR / "colors.tsv",
    output:
        BAYPASS_FIGURES,
    params:
        cfg=cfg_json("params", "figures", "input", "genome", analysis="baypass"),
        script=BAYPASS_SCRIPT,
        groups=BAYPASS_GROUPS,
        outdir=BAYPASS_DIR,
        figdir=BAYPASS_DIR / "figures",
    log:
        RESULTS / "logs" / "selection_baypass_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "selection_baypass_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --groups {params.groups:q} "
        "--outdir {params.outdir:q} --colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"


# ---- Selection annotation (optional module): outliers, nearest genes (snpEff), gene lists -------
from moira import annotation as moira_annotation

ANNOT_DIR = RESULTS / "selection" / "annotation"
GENE_LIST_DIR = RESULTS / "selection" / "gene_lists"
ANNOT_WORK = SCRATCH / "annotation"
SNPEFF_DIR = SCRATCH / "snpeff"
SNPEFF_DB = SNPEFF_DIR / "data" / moira_annotation.GENOME / "snpEffectPredictor.bin"
ANNOT_SCRIPT = Path(workflow.basedir) / "scripts" / "selection_annotation.py"
_annot = moira_annotation.ANALYSIS.settings(config)
ANNOT_TABLES = [ANNOT_DIR / f"{n}.tsv" for n in moira_annotation.TABLE_NAMES]
ANNOT_LISTS = []

if enable_analysis("selection_annotation", moira_annotation):
    ANNOT_LISTS = [GENE_LIST_DIR / f"{n}.txt"
                   for n in moira_annotation.list_names(H12_GROUPS, XPEHH_CONTRASTS, BAYPASS_CONTRASTS)]
    _missing = [m for m, ran in (("h12", H12_GROUPS), ("xpehh", XPEHH_CONTRASTS), ("baypass", BAYPASS_CONTRASTS))
                if not ran]
    _annot_notes = [f"percentiles: {moira_annotation.percentiles(config)}; XP-EHH peak spacing "
                    f"{_annot['peak_spacing']} bp"]
    if _missing:
        _annot_notes.append(f"selection_annotation: {', '.join(_missing)} did not run (not enabled or skipped); "
                            "no three-way intersection")
        warn(_annot_notes[-1])
    TARGETS += [ANNOT_DIR / "thresholds.tsv", *ANNOT_TABLES, *ANNOT_LISTS]
    dashboard_entry("selection_annotation", "Selection outliers, nearest genes and gene lists", [],
                    [ANNOT_DIR / "thresholds.tsv", ANNOT_DIR / "xpehh_peaks.tsv"], _annot, [], _annot_notes)


rule selection_annotation_db:
    input:
        annotation=lambda wc: config["input"]["annotation"],
        reference=lambda wc: config["input"]["reference"],
    output:
        SNPEFF_DB,
    params:
        script=ANNOT_SCRIPT,
        dbdir=SNPEFF_DIR,
    log:
        RESULTS / "logs" / "selection_annotation_db.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "selection_annotation_db.tsv"
    shell:
        "python {params.script:q} build-db --annotation {input.annotation:q} --reference {input.reference:q} "
        "--dbdir {params.dbdir:q} --mem-mb {resources.mem_mb} 2> {log:q}"


rule selection_annotation_outliers:
    input:
        h12=[H12_DIR / f"{g}.h12.tsv" for g in H12_GROUPS],
        xpehh=[XPEHH_DIR / f"{c}.xpehh.tsv" for c in XPEHH_CONTRASTS],
        xtx=[BAYPASS_DIR / "xtx.tsv"] if BAYPASS_CONTRASTS else [],
        c2=[BAYPASS_DIR / f"{c}.c2.tsv" for c in BAYPASS_CONTRASTS],
    output:
        thresholds=ANNOT_DIR / "thresholds.tsv",
        table=ANNOT_WORK / "outliers.tsv",
        bed=ANNOT_WORK / "outliers.bed",
    params:
        cfg=cfg_json("params", analysis="selection_annotation"),
        script=ANNOT_SCRIPT,
    log:
        RESULTS / "logs" / "selection_annotation_outliers.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "selection_annotation_outliers.tsv"
    shell:
        "python {params.script:q} outliers --config-json {params.cfg:q} --h12 {input.h12:q} "
        "--xpehh {input.xpehh:q} --xtx {input.xtx:q} --c2 {input.c2:q} --thresholds {output.thresholds:q} "
        "--table {output.table:q} --bed {output.bed:q} 2> {log:q}"


rule selection_annotation_closest:
    input:
        bed=ANNOT_WORK / "outliers.bed",
        db=SNPEFF_DB,
    output:
        ANNOT_WORK / "closest.bed",
    params:
        config=SNPEFF_DIR / "snpEff.config",
        data=SNPEFF_DIR / "data",
        genome=moira_annotation.GENOME,
    log:
        RESULTS / "logs" / "selection_annotation_closest.log",
    conda:
        "../envs/cli-genomics.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "selection_annotation_closest.tsv"
    shell:
        "if [ -s {input.bed:q} ]; then snpEff -Xmx{resources.mem_mb}m closest -bed -config {params.config:q} "
        "-dataDir \"$(cd {params.data:q} && pwd)\" {params.genome} {input.bed:q} > {output:q} 2> {log:q}; "
        "else : > {output:q}; echo 'no outlier' > {log:q}; fi"


rule selection_annotation_annotate:
    input:
        outliers=ANNOT_WORK / "outliers.tsv",
        closest=ANNOT_WORK / "closest.bed",
        annotation=lambda wc: config["input"]["annotation"],
    output:
        ANNOT_TABLES,
        ANNOT_LISTS,
    params:
        script=ANNOT_SCRIPT,
        h12_groups=H12_GROUPS,
        xpehh_contrasts=XPEHH_CONTRASTS,
        baypass_contrasts=BAYPASS_CONTRASTS,
        outdir=ANNOT_DIR,
        listdir=GENE_LIST_DIR,
    log:
        RESULTS / "logs" / "selection_annotation_annotate.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "selection_annotation_annotate.tsv"
    shell:
        "python {params.script:q} annotate --outliers {input.outliers:q} --closest {input.closest:q} "
        "--annotation {input.annotation:q} --h12-groups {params.h12_groups:q} "
        "--xpehh-contrasts {params.xpehh_contrasts:q} --baypass-contrasts {params.baypass_contrasts:q} "
        "--outdir {params.outdir:q} --listdir {params.listdir:q} 2> {log:q}"
