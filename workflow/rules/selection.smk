# Selection: H12 per group in fixed SNP windows (phased data); XP-EHH (phased data) and
# windowed Fst/Dxy per pair of groups.
from moira import h12 as moira_h12

H12_DIR = RESULTS / "selection" / "h12"
H12_SCRIPT = Path(workflow.basedir) / "scripts" / "selection_h12.py"
_h12 = moira_h12.ANALYSIS.settings(config)
H12_MASKED = use_mask(config, "h12")
H12_GROUPS, H12_CHROMS, H12_FIGURES = [], [], []

if enable_analysis("h12", moira_h12):
    if not config["input"]["vcf"]["phased"]:
        warn("h12 needs a phased VCF (input.vcf.phased is false): skipped")
    else:
        _policy = moira_groups.group_policy("h12", GROUPS, config["min_group_size"])
        H12_GROUPS = [g for g in GROUPS if _policy[g] != "skip"]
        H12_CHROMS = moira_h12.ANALYSIS.chromosomes(config)
        if not H12_GROUPS:
            warn("h12: no group reaches the minimum group size; no H12 computed")
        H12_FIGURES = figure_files(H12_DIR / "figures", [f"h12_{g}" for g in H12_GROUPS])
        TARGETS += [*(H12_DIR / f"{g}.h12.tsv" for g in H12_GROUPS), *H12_FIGURES]
    dashboard_entry("h12", "H12 (Garud) in fixed SNP windows", H12_FIGURES,
                    [H12_DIR / f"{g}.h12.tsv" for g in H12_GROUPS], _h12,
                    ["h12-site-filter", "scikit-allel2-version"],
                    [] if config["input"]["vcf"]["phased"] else ["skipped: the VCF is not declared phased"])


rule selection_h12_scan:
    input:
        bcf=STAGES / "group" / "{group}" / ("masked" if H12_MASKED else "unmasked") / "biallelic" / "{chrom}.bcf",
    output:
        H12_DIR / "chromosomes" / "{group}" / "{chrom}.tsv",
    params:
        cfg=cfg_json("params", "regions", analysis="h12"),
        script=H12_SCRIPT,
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
        "--chrom {wildcards.chrom} --bcf {input.bcf:q} --out {output:q} 2> {log:q}"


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


# ---- XP-EHH (phased data) and windowed Fst/Dxy, every pair once ---------------------------------
from moira import windowed_fst_dxy as moira_wfd
from moira import xpehh as moira_xpehh


def scan_pairs(name):
    """Pairs of groups reaching the minimum size, each once (A before B)."""
    policy = moira_groups.group_policy(name, GROUPS, config["min_group_size"])
    pairs = moira_groups.symmetric_contrasts(CONTRASTS, [g for g in GROUPS if policy[g] != "skip"])
    if not pairs:
        warn(f"{name}: fewer than 2 groups reach the minimum group size; nothing computed")
    return pairs


XPEHH_DIR = RESULTS / "selection" / "xpehh"
XPEHH_SCRIPT = Path(workflow.basedir) / "scripts" / "selection_xpehh.py"
_xpehh = moira_xpehh.ANALYSIS.settings(config)
XPEHH_PAIRS, XPEHH_CHROMS, XPEHH_FIGURES = [], [], []

if enable_analysis("xpehh", moira_xpehh):
    if not config["input"]["vcf"]["phased"]:
        warn("xpehh needs a phased VCF (input.vcf.phased is false): skipped")
    else:
        XPEHH_PAIRS = scan_pairs("xpehh")
        XPEHH_CHROMS = moira_xpehh.ANALYSIS.chromosomes(config)
        XPEHH_FIGURES = figure_files(XPEHH_DIR / "figures", [f"xpehh_{c}" for c in XPEHH_PAIRS])
        TARGETS += [*(XPEHH_DIR / f"{c}.xpehh.tsv" for c in XPEHH_PAIRS), *XPEHH_FIGURES]
    dashboard_entry("xpehh", "XP-EHH (standardised over the genome)", XPEHH_FIGURES,
                    [XPEHH_DIR / f"{c}.xpehh.tsv" for c in XPEHH_PAIRS], _xpehh,
                    ["xpehh-standardization", "scikit-allel2-version"],
                    [] if config["input"]["vcf"]["phased"] else ["skipped: the VCF is not declared phased"])

WFD_DIR = RESULTS / "selection" / "windowed_fst_dxy"
WFD_SCRIPT = Path(workflow.basedir) / "scripts" / "selection_windowed_fst_dxy.py"
_wfd = moira_wfd.ANALYSIS.settings(config)
WFD_PAIRS, WFD_CHROMS, WFD_FIGURES = [], [], []

if enable_analysis("windowed_fst_dxy", moira_wfd):
    WFD_PAIRS = scan_pairs("windowed_fst_dxy")
    WFD_CHROMS = moira_wfd.ANALYSIS.chromosomes(config)
    WFD_FIGURES = figure_files(WFD_DIR / "figures",
                               [f"windowed_{k}_{c}" for c in WFD_PAIRS for k in ("fst", "dxy")])
    TARGETS += [*(WFD_DIR / f"{c}.windowed_fst_dxy.tsv" for c in WFD_PAIRS), *WFD_FIGURES]
    dashboard_entry("windowed_fst_dxy", "Hudson Fst and Dxy in windows of SNPs", WFD_FIGURES,
                    [WFD_DIR / f"{c}.windowed_fst_dxy.tsv" for c in WFD_PAIRS], _wfd, ["scikit-allel2-version"])


rule selection_xpehh_compute:
    input:
        zarr=STAGES / "profile" / _xpehh["profile"] / "{chrom}.zarr",
        samples=CHECK_DIR / "samples.tsv",
    output:
        XPEHH_DIR / "chromosomes" / "{contrast}" / "{chrom}.tsv",
    params:
        cfg=cfg_json("params", "regions", analysis="xpehh"),
        script=XPEHH_SCRIPT,
    wildcard_constraints:
        contrast="|".join(re.escape(c) for c in XPEHH_PAIRS) or "^$",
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
        "--out {output:q} 2> {log:q}"


rule selection_xpehh_gather:
    input:
        lambda wc: [XPEHH_DIR / "chromosomes" / wc.contrast / f"{c}.tsv" for c in XPEHH_CHROMS],
    output:
        XPEHH_DIR / "{contrast}.xpehh.tsv",
    params:
        script=XPEHH_SCRIPT,
    wildcard_constraints:
        contrast="|".join(re.escape(c) for c in XPEHH_PAIRS) or "^$",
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
        tables=[XPEHH_DIR / f"{c}.xpehh.tsv" for c in XPEHH_PAIRS],
        colors=FIG_DIR / "colors.tsv",
    output:
        XPEHH_FIGURES,
    params:
        cfg=cfg_json("params", "figures", "input", "genome", analysis="xpehh"),
        script=XPEHH_SCRIPT,
        contrasts=XPEHH_PAIRS,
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
        zarr=STAGES / "profile" / _wfd["profile"] / "{chrom}.zarr",
        samples=CHECK_DIR / "samples.tsv",
        mask=lambda wc: [p] if (p := mask_path(config, "windowed_fst_dxy", wc.chrom)) else [],
    output:
        WFD_DIR / "chromosomes" / "{contrast}" / "{chrom}.tsv",
    params:
        cfg=cfg_json("params", "regions", "input", "genome", "paths", "dataset", analysis="windowed_fst_dxy"),
        script=WFD_SCRIPT,
    wildcard_constraints:
        contrast="|".join(re.escape(c) for c in WFD_PAIRS) or "^$",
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
        lambda wc: [WFD_DIR / "chromosomes" / wc.contrast / f"{c}.tsv" for c in WFD_CHROMS],
    output:
        WFD_DIR / "{contrast}.windowed_fst_dxy.tsv",
    params:
        script=WFD_SCRIPT,
    wildcard_constraints:
        contrast="|".join(re.escape(c) for c in WFD_PAIRS) or "^$",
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
        tables=[WFD_DIR / f"{c}.windowed_fst_dxy.tsv" for c in WFD_PAIRS],
        colors=FIG_DIR / "colors.tsv",
    output:
        WFD_FIGURES,
    params:
        cfg=cfg_json("params", "figures", "input", "genome", analysis="windowed_fst_dxy"),
        script=WFD_SCRIPT,
        contrasts=WFD_PAIRS,
        figdir=WFD_DIR / "figures",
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
