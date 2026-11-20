# Diversity: pi, Watterson theta, Tajima's D, Fst, doubleton sharing, ROH and LD decay.
from moira import pi_theta_tajima as moira_ptt
import re
import shlex

from moira.mask import mask_path, use_mask
from moira.resources import attempt_mem

PTT_DIR = RESULTS / "diversity" / "pi_theta_tajima"
PTT_SCRIPT = Path(workflow.basedir) / "scripts" / "diversity_pi_theta_tajima.py"
PTT_MASKED = use_mask(config, "pi_theta_tajima")

if enable_analysis("pi_theta_tajima", moira_ptt):
    if not PTT_MASKED:
        _denominator = ("the length of region set '" + moira_ptt.ANALYSIS.settings(config)["region_set"] + "'"
                        if moira_ptt.ANALYSIS.settings(config).get("region_set") else "chromosome length")
        warn("pi_theta_tajima: no callable mask (params.pi_theta_tajima.use_mask is false); "
             f"windows are plain genomic windows and {_denominator} is the denominator")
    PTT_CHROMS = moira_ptt.ANALYSIS.chromosomes(config)
    PTT_GROUPS = list(GROUPS)
    PTT_FIGURES = figure_files(PTT_DIR / "figures", [f"pi_theta_tajima_{s}" for s in moira_ptt.STATS])
    TARGETS += [*(PTT_DIR / f"{g}.windows.tsv" for g in PTT_GROUPS), *PTT_FIGURES]
    dashboard_entry("pi_theta_tajima", "Nucleotide diversity, Watterson's theta and Tajima's D", PTT_FIGURES,
                    [PTT_DIR / f"{g}.windows.tsv" for g in PTT_GROUPS],
                    moira_ptt.ANALYSIS.settings(config), ["scikit-allel2-version"])
else:
    PTT_CHROMS, PTT_GROUPS, PTT_FIGURES = [], [], []


def ptt_mask(wildcards):
    m = mask_path(config, "pi_theta_tajima", wildcards.chrom, wildcards.group)
    return [m] if m else []


rule diversity_pi_theta_tajima_compute:
    input:
        bcf=STAGES / "group" / "{group}" / ("masked" if PTT_MASKED else "unmasked") / "multiallelic" / "{chrom}.bcf",
        mask=ptt_mask,
    output:
        PTT_DIR / "chromosomes" / "{group}" / "{chrom}.tsv",
    params:
        cfg=cfg_json("params", "regions", "input", analysis="pi_theta_tajima"),
        script=PTT_SCRIPT,
        mask=lambda wc, input: f"--mask {shlex.quote(str(input.mask[0]))}" if input.mask else "",
    log:
        RESULTS / "logs" / "diversity_pi_theta_tajima_compute" / "{group}.{chrom}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_pi_theta_tajima_compute" / "{group}.{chrom}.tsv"
    shell:
        "python {params.script:q} compute --config-json {params.cfg:q} --chrom {wildcards.chrom} "
        "--bcf {input.bcf:q} {params.mask} --out {output:q} 2> {log:q}"


rule diversity_pi_theta_tajima_gather:
    input:
        lambda wc: [PTT_DIR / "chromosomes" / wc.group / f"{c}.tsv" for c in PTT_CHROMS],
    output:
        PTT_DIR / "{group}.windows.tsv",
    params:
        script=PTT_SCRIPT,
    log:
        RESULTS / "logs" / "diversity_pi_theta_tajima_gather" / "{group}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_pi_theta_tajima_gather" / "{group}.tsv"
    shell:
        "python {params.script:q} gather --parts {input:q} --out {output:q} 2> {log:q}"


rule diversity_pi_theta_tajima_figures:
    input:
        tables=[PTT_DIR / f"{g}.windows.tsv" for g in PTT_GROUPS],
        colors=FIG_DIR / "colors.tsv",
    output:
        PTT_FIGURES,
    params:
        cfg=cfg_json("figures"),
        script=PTT_SCRIPT,
        groups=PTT_GROUPS,
        figdir=PTT_DIR / "figures",
    log:
        RESULTS / "logs" / "diversity_pi_theta_tajima_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_pi_theta_tajima_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --tables {input.tables:q} "
        "--groups {params.groups:q} --colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"


# ---- Fst (Hudson, block jackknife) --------------------------------------------------------------
from moira import fst as moira_fst

FST_DIR = RESULTS / "diversity" / "fst"
FST_SCRIPT = Path(workflow.basedir) / "scripts" / "diversity_fst.py"
_fst = moira_fst.ANALYSIS.settings(config)

if enable_analysis("fst", moira_fst):
    _policy = moira_groups.group_policy("fst", GROUPS, config["min_group_size"])
    FST_GROUPS = [g for g in GROUPS if _policy[g] != "skip"]
    FST_PAIRS = moira_groups.symmetric_contrasts(CONTRASTS, FST_GROUPS)
    FST_CHROMS = moira_fst.ANALYSIS.chromosomes(config)
    if not FST_PAIRS:
        warn("fst: fewer than 2 groups reach the minimum group size; no Fst computed")
else:
    FST_GROUPS, FST_PAIRS, FST_CHROMS = [], [], []
FST_FIGURES = figure_files(FST_DIR / "figures", ["fst_heatmap"]) if FST_PAIRS else []
if FST_PAIRS:
    TARGETS += [FST_DIR / "fst.tsv", *FST_FIGURES]
if "fst" in config["analyses"]:
    dashboard_entry("fst", "Fst (Hudson, block-jackknife standard error)", FST_FIGURES,
                    [FST_DIR / "fst.tsv"] if FST_PAIRS else [], _fst, ["scikit-allel2-version"])


rule diversity_fst_compute:
    input:
        zarr=expand(STAGES / "profile" / _fst["profile"] / "{chrom}.zarr", chrom=FST_CHROMS),
        samples=CHECK_DIR / "samples.tsv",
    output:
        FST_DIR / "pairs" / "{contrast}.tsv",
    params:
        cfg=cfg_json("params", "regions", analysis="fst"),
        script=FST_SCRIPT,
        chroms=FST_CHROMS,
    wildcard_constraints:
        contrast="|".join(re.escape(c) for c in CONTRASTS) or "^$",
    log:
        RESULTS / "logs" / "diversity_fst_compute" / "{contrast}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(8000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_fst_compute" / "{contrast}.tsv"
    shell:
        "python {params.script:q} compute --config-json {params.cfg:q} --zarrs {input.zarr:q} "
        "--chroms {params.chroms} --samples {input.samples:q} --contrast {wildcards.contrast:q} "
        "--out {output:q} 2> {log:q}"


rule diversity_fst_gather:
    input:
        [FST_DIR / "pairs" / f"{c}.tsv" for c in FST_PAIRS],
    output:
        fst=FST_DIR / "fst.tsv",
        se=FST_DIR / "fst_se.tsv",
        z=FST_DIR / "fst_zscore.tsv",
        pairs=FST_DIR / "fst_pairs.tsv",
    params:
        script=FST_SCRIPT,
        groups=FST_GROUPS,
        outdir=FST_DIR,
    log:
        RESULTS / "logs" / "diversity_fst_gather.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_fst_gather.tsv"
    shell:
        "python {params.script:q} gather --parts {input:q} --groups {params.groups:q} "
        "--outdir {params.outdir:q} 2> {log:q}"


rule diversity_fst_figures:
    input:
        fst=FST_DIR / "fst.tsv",
        z=FST_DIR / "fst_zscore.tsv",
        colors=FIG_DIR / "colors.tsv",
    output:
        FST_FIGURES,
    params:
        cfg=cfg_json("figures"),
        script=FST_SCRIPT,
        outdir=FST_DIR,
        figdir=FST_DIR / "figures",
    log:
        RESULTS / "logs" / "diversity_fst_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_fst_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --outdir {params.outdir:q} "
        "--colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"


# ---- Doubleton sharing ---------------------------------------------------------------------------
from moira import doubletons as moira_dbl

DBL_DIR = RESULTS / "diversity" / "doubletons"
DBL_SCRIPT = Path(workflow.basedir) / "scripts" / "diversity_doubletons.py"
_dbl = moira_dbl.ANALYSIS.settings(config)
DBL_GROUPS, DBL_CHROMS, DBL_FIGURES = [], [], []

if enable_analysis("doubletons", moira_dbl):
    _policy = moira_groups.group_policy("doubletons", GROUPS, config["min_group_size"])
    DBL_GROUPS = [g for g in GROUPS if _policy[g] != "skip"]
    if len(DBL_GROUPS) < 2:
        warn("doubletons: fewer than 2 groups reach the minimum group size; no doubleton sharing")
        DBL_GROUPS = []
    else:
        DBL_CHROMS = moira_dbl.ANALYSIS.chromosomes(config)
        DBL_FIGURES = figure_files(DBL_DIR / "figures", ["doubletons_heatmap"])
        TARGETS += [DBL_DIR / "doubletons.tsv", *DBL_FIGURES]
    dashboard_entry("doubletons", "Doubleton sharing", DBL_FIGURES,
                    [DBL_DIR / "doubletons.tsv"] if DBL_GROUPS else [], _dbl,
                    ["doubleton-coverage", "doubleton-bootstrap-se", "derived-seeds"])


rule diversity_doubletons_subsample:
    input:
        samples=CHECK_DIR / "samples.tsv",
    output:
        DBL_DIR / "doubletons_samples.tsv",
    params:
        cfg=cfg_json("seed"),
        script=DBL_SCRIPT,
        groups=DBL_GROUPS,
    log:
        RESULTS / "logs" / "diversity_doubletons_subsample.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_doubletons_subsample.tsv"
    shell:
        "python {params.script:q} subsample --config-json {params.cfg:q} --samples {input.samples:q} "
        "--groups {params.groups:q} --out {output:q} 2> {log:q}"


rule diversity_doubletons_compute:
    input:
        zarr=STAGES / "profile" / _dbl["profile"] / "{chrom}.zarr",
        subsample=DBL_DIR / "doubletons_samples.tsv",
    output:
        temp(SCRATCH / "doubletons" / "{chrom}.shared.npy"),
    params:
        cfg=cfg_json("params", "regions", analysis="doubletons"),
        script=DBL_SCRIPT,
    log:
        RESULTS / "logs" / "diversity_doubletons_compute" / "{chrom}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_doubletons_compute" / "{chrom}.tsv"
    shell:
        "python {params.script:q} compute --config-json {params.cfg:q} --zarr {input.zarr:q} "
        "--chrom {wildcards.chrom} --subsample {input.subsample:q} --out {output:q} 2> {log:q}"


rule diversity_doubletons_gather:
    input:
        parts=expand(SCRATCH / "doubletons" / "{chrom}.shared.npy", chrom=DBL_CHROMS),
        subsample=DBL_DIR / "doubletons_samples.tsv",
    output:
        DBL_DIR / "doubletons.tsv",
    params:
        cfg=cfg_json("params", "seed", analysis="doubletons"),
        script=DBL_SCRIPT,
        outdir=DBL_DIR,
    log:
        RESULTS / "logs" / "diversity_doubletons_gather.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_doubletons_gather.tsv"
    shell:
        "python {params.script:q} gather --config-json {params.cfg:q} --parts {input.parts:q} "
        "--subsample {input.subsample:q} "
        "--outdir {params.outdir:q} 2> {log:q}"


rule diversity_doubletons_figures:
    input:
        table=DBL_DIR / "doubletons.tsv",
        colors=FIG_DIR / "colors.tsv",
    output:
        DBL_FIGURES,
    params:
        cfg=cfg_json("figures"),
        script=DBL_SCRIPT,
        outdir=DBL_DIR,
        figdir=DBL_DIR / "figures",
    log:
        RESULTS / "logs" / "diversity_doubletons_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_doubletons_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --outdir {params.outdir:q} "
        "--colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"


# ---- Runs of homozygosity and FROH ---------------------------------------------------------------
from moira import roh as moira_roh

ROH_DIR = RESULTS / "diversity" / "roh"
ROH_SCRIPT = Path(workflow.basedir) / "scripts" / "diversity_roh.py"
ROH_MASKED = use_mask(config, "roh")
GROUP_OF = {c: g for g, members in GROUPS.items() for c in members}
ROH_SAMPLES, ROH_CHROMS, ROH_FIGURES = [], [], []


def roh_mem_mb(wildcards, attempt):
    """The HMM keeps per-base arrays: about 0.1 GB per Mb of the longest analysed
    chromosome (scikit-allel2 documents ~4 GB for 50 Mb), at least 4 GB."""
    from moira.inputcheck import read_fai
    longest = max((read_fai(Path(config["input"]["reference"]))[c] for c in ROH_CHROMS), default=0)
    return max(4000, int(longest / 1e6 * 100)) * attempt

if enable_analysis("roh", moira_roh):
    if not ROH_MASKED:
        warn("roh: no callable mask (params.roh.use_mask is false); every base counts as "
             "callable and chromosome length is the FROH denominator")
    ROH_SAMPLES = sorted(GROUP_OF)
    ROH_CHROMS = moira_roh.ANALYSIS.chromosomes(config)
    ROH_FIGURES = figure_files(ROH_DIR / "figures", ["roh_froh"])
    TARGETS += [ROH_DIR / "froh.tsv", ROH_DIR / "roh_segments.tsv", *ROH_FIGURES]
    dashboard_entry("roh", "Runs of homozygosity and FROH", ROH_FIGURES,
                    [ROH_DIR / "froh.tsv", ROH_DIR / "roh_segments.tsv"], moira_roh.ANALYSIS.settings(config),
                    ["weighted-froh", "roh-missing-genotypes", "scikit-allel2-version"])


def roh_inputs(wildcards):
    g = GROUP_OF[wildcards.sample]
    masking = "masked" if ROH_MASKED else "unmasked"
    out = {"bcf": [STAGES / "group" / g / masking / "multiallelic" / f"{c}.bcf" for c in ROH_CHROMS]}
    out["mask"] = [mask_path(config, "roh", c, g) for c in ROH_CHROMS] if ROH_MASKED else []
    return out


rule diversity_roh_sample:
    input:
        unpack(roh_inputs),
    output:
        roh=ROH_DIR / "samples" / "{sample}.roh.tsv",
        froh=ROH_DIR / "samples" / "{sample}.froh.tsv",
    params:
        cfg=cfg_json("params", "regions", "input", analysis="roh"),
        script=ROH_SCRIPT,
        chroms=ROH_CHROMS,
        masks=lambda wc, input: " ".join(shlex.quote(str(m)) for m in input.mask),
    wildcard_constraints:
        sample="|".join(re.escape(c) for c in GROUP_OF) or "^$",
    log:
        RESULTS / "logs" / "diversity_roh_sample" / "{sample}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=roh_mem_mb,
    benchmark:
        RESULTS / "benchmarks" / "diversity_roh_sample" / "{sample}.tsv"
    shell:
        "python {params.script:q} sample --config-json {params.cfg:q} --code {wildcards.sample:q} "
        "--chroms {params.chroms} --bcfs {input.bcf:q} --masks {params.masks} "
        "--out-roh {output.roh:q} --out-froh {output.froh:q} 2> {log:q}"


rule diversity_roh_gather:
    input:
        roh=[ROH_DIR / "samples" / f"{c}.roh.tsv" for c in ROH_SAMPLES],
        froh=[ROH_DIR / "samples" / f"{c}.froh.tsv" for c in ROH_SAMPLES],
        samples=CHECK_DIR / "samples.tsv",
    output:
        froh=ROH_DIR / "froh.tsv",
        segments=ROH_DIR / "roh_segments.tsv",
    params:
        script=ROH_SCRIPT,
        outdir=ROH_DIR,
    log:
        RESULTS / "logs" / "diversity_roh_gather.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_roh_gather.tsv"
    shell:
        "python {params.script:q} gather --roh {input.roh:q} --froh {input.froh:q} "
        "--samples {input.samples:q} --outdir {params.outdir:q} 2> {log:q}"


rule diversity_roh_figures:
    input:
        froh=ROH_DIR / "froh.tsv",
        colors=FIG_DIR / "colors.tsv",
    output:
        ROH_FIGURES,
    params:
        cfg=cfg_json("figures", "seed"),
        script=ROH_SCRIPT,
        outdir=ROH_DIR,
        figdir=ROH_DIR / "figures",
    log:
        RESULTS / "logs" / "diversity_roh_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_roh_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --outdir {params.outdir:q} "
        "--colors {input.colors:q} --figdir {params.figdir:q} 2> {log:q}"


# ---- LD decay -----------------------------------------------------------------------------------
from moira import ld_decay as moira_ld

LD_DIR = RESULTS / "diversity" / "ld_decay"
LD_SCRIPT = Path(workflow.basedir) / "scripts" / "diversity_ld_decay.py"
_ld = moira_ld.ANALYSIS.settings(config)
LD_MASKED = use_mask(config, "ld_decay")
LD_GROUPS, LD_CHROMS, LD_FIGURES = [], [], []

if enable_analysis("ld_decay", moira_ld):
    _policy = moira_groups.group_policy("ld_decay", GROUPS, config["min_group_size"])
    LD_GROUPS = [g for g in GROUPS if _policy[g] != "skip"]
    LD_CHROMS = moira_ld.ANALYSIS.chromosomes(config)
    if not LD_MASKED:
        warn("ld_decay: no callable mask (params.ld_decay.use_mask is false)")
    if LD_GROUPS:
        LD_FIGURES = figure_files(LD_DIR / "figures", [f"ld_decay_{g}" for g in LD_GROUPS])
        TARGETS += [LD_DIR / "ld_decay.tsv", *LD_FIGURES]
    else:
        warn("ld_decay: no group reaches the minimum group size; no LD decay")
    dashboard_entry("ld_decay", "LD decay", LD_FIGURES, [LD_DIR / "ld_decay.tsv"] if LD_GROUPS else [], _ld,
                    ["ld-permutation", "ld-missing-genotypes", "derived-seeds"])


def ld_mask(wildcards):
    m = mask_path(config, "ld_decay", wildcards.chrom, wildcards.group)
    return [m] if m else []


rule diversity_ld_decay_compute:
    input:
        zarr=STAGES / "profile" / _ld["profile"] / "{chrom}.zarr",
        samples=CHECK_DIR / "samples.tsv",
        mask=ld_mask,
    output:
        LD_DIR / "curves" / "{group}" / "{chrom}.tsv",
    params:
        cfg=cfg_json("params", "regions", "input", "seed", analysis="ld_decay"),
        script=LD_SCRIPT,
        mask=lambda wc, input: f"--mask {shlex.quote(str(input.mask[0]))}" if input.mask else "",
    log:
        RESULTS / "logs" / "diversity_ld_decay_compute" / "{group}.{chrom}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(4000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_ld_decay_compute" / "{group}.{chrom}.tsv"
    shell:
        "python {params.script:q} compute --config-json {params.cfg:q} --zarr {input.zarr:q} "
        "--chrom {wildcards.chrom} --group {wildcards.group:q} --samples {input.samples:q} "
        "{params.mask} --out {output:q} 2> {log:q}"


rule diversity_ld_decay_gather:
    input:
        [LD_DIR / "curves" / g / f"{c}.tsv" for g in LD_GROUPS for c in LD_CHROMS],
    output:
        LD_DIR / "ld_decay.tsv",
    params:
        script=LD_SCRIPT,
    log:
        RESULTS / "logs" / "diversity_ld_decay_gather.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_ld_decay_gather.tsv"
    shell:
        "python {params.script:q} gather --parts {input:q} --out {output:q} 2> {log:q}"


rule diversity_ld_decay_figures:
    input:
        table=LD_DIR / "ld_decay.tsv",
        colors=FIG_DIR / "colors.tsv",
    output:
        LD_FIGURES,
    params:
        cfg=cfg_json("figures"),
        script=LD_SCRIPT,
        groups=LD_GROUPS,
        chroms=LD_CHROMS,
        figdir=LD_DIR / "figures",
    log:
        RESULTS / "logs" / "diversity_ld_decay_figures.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    resources:
        mem_mb=attempt_mem(2000),
    benchmark:
        RESULTS / "benchmarks" / "diversity_ld_decay_figures.tsv"
    shell:
        "python {params.script:q} plot --config-json {params.cfg:q} --table {input.table:q} "
        "--groups {params.groups:q} --chroms {params.chroms} --colors {input.colors:q} "
        "--figdir {params.figdir:q} 2> {log:q}"
