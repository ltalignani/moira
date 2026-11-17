# Moira: a generic local population-genomics pipeline

Status: ready-for-agent

Vocabulary follows the project glossary (analysis category, analysis, population group, contrast, sample metadata table, dataset config, raw VCF, data stage, optional module, validation, AI report). Decision history lives in the wayfinder map and its closed tickets; this document consolidates their outcomes.

## Problem Statement

A population geneticist has years of exploratory work on population structure, genetic diversity, demographic history and selection scans, spread over notebooks and scripts with many redundant, partly broken versions. Inputs are scattered, population labels and sample counts disagree between files, random seeds are missing or inconsistent, several methods are statistically flawed (a degenerate panmixia test, a placeholder standard error, a wrongly defined coverage threshold, per-chromosome BayPass covariance matrices dominated by an inversion), and nothing can be rerun end to end. The researcher wants one reproducible, local, automated workflow that works for any species and any set of populations (species with inversions or without, for example mosquitoes or marine mammals), starting from the raw genotype file their upstream variant-calling pipeline produces, and that can also be driven from Claude.

## Solution

Moira is a local Snakemake pipeline. The user supplies a dataset config, a raw VCF containing all sites, a reference genome (plus an optional gene annotation) and a sample metadata table. Moira checks the inputs, derives every data stage and a callable-site mask itself, and runs the enabled analyses of four categories (structure, diversity, demographic history, selection) for every population group and every contrast. Each analysis produces tables and standalone figures. A validation target compares Moira's results with the results of the existing exploratory analyses. Optional modules add inversion karyotyping, selection annotation with gene lists for a manual enrichment step, AI-written draft reports, and an MCP server so Claude can inspect and (when allowed) run the pipeline. Everything tunable is a config parameter, and every random step is seeded from one global seed.

## User Stories

1. As a researcher, I want to describe my dataset in one config file, so that the same pipeline runs on any species or population set without code changes.
2. As a researcher, I want the config checked against a schema before anything runs, so that mistakes fail immediately instead of hours into a computation.
3. As a researcher, I want a clear error when an enabled analysis lacks a required species parameter, so that I never run with a silently wrong mutation or recombination rate.
4. As a researcher, I want to provide a sample metadata table whose only required column is the sample identifier `code`, so that I can reuse my existing tables.
5. As a researcher, I want to choose which metadata column defines population groups, so that I can analyse by population, site or any other attribute.
6. As a researcher, I want an optional exclusion list (for example relatives), so that excluded samples never enter any analysis.
7. As a researcher, I want all pairwise contrasts between groups generated automatically, so that I never maintain contrast lists or matrices by hand.
8. As a researcher, I want groups smaller than a configurable minimum (default 8) skipped with a message for the tests that need it, so that unreliable results are not produced silently.
9. As a researcher, I want per-group statistics such as diversity still computed for small groups with a warning, so that I keep the information but know its limits.
10. As a researcher, I want optional metadata columns (sex, year, ecology label) usable in figures, so that I can colour or shape points without changing code.
11. As a researcher, I want to declare my genome with typed chromosomes, so that only autosomes are analysed by default and sex or mitochondrial chromosomes are excluded.
12. As a researcher, I want to define named region sets in the config, so that each analysis can use inversion-free or otherwise chosen regions.
13. As a researcher, I want to declare mutation rate, recombination rate (constant or a genetic map) and generation time, so that demographic results are scaled correctly for my species.
14. As a researcher, I want to list exactly which analyses and optional modules to run, so that nothing runs that I did not ask for.
15. As a researcher, I want inversions declared as regions (name, chromosome, start, end), so that species without inversions simply have no karyotyping.
16. As a researcher, I want to supply an all-sites raw VCF straight from my IFB pipeline, so that I do not hand-prepare filtered files.
17. As a researcher, I want variants-only VCFs still accepted, so that datasets without invariant sites remain usable.
18. As a researcher, I want an input check that verifies the index, contig names and lengths, sample presence, ploidy and declared phasing, so that bad inputs are caught before any computation.
19. As a researcher, I want sites with spanning alleles and indels flagged and dropped, so that analyses only see sites they support.
20. As a researcher, I want an input report (site, sample and multiallelic counts), so that I can sanity-check what Moira read.
21. As a researcher, I want optional renaming of VCF sample names by a table or a regular expression, so that VCF and metadata names can differ.
22. As a researcher, I want optional genotype-level filters (minimum quality and depth) off by default, so that Moira never filters without being asked.
23. As a researcher, I want an optional checksum manifest verified at startup, so that corrupted transfers from the cluster are detected.
24. As a researcher, I want Moira never to connect to the cluster, so that data movement stays under my control.
25. As a researcher, I want a callable-site mask derived from the all-sites VCF using called fraction, depth range and PASS status, so that diversity denominators are correct without a separate accessibility file.
26. As a researcher, I want one mask per group and one global mask, so that intra-group statistics and between-group analyses each use the sites they need.
27. As a researcher, I want to intersect an external mask (mappability, repeats) with the derived one, so that I can add outside knowledge.
28. As a researcher, I want a warning and a chromosome-length fallback when no mask is possible, so that I know when diversity is less trustworthy.
29. As a researcher, I want to switch the mask off per analysis, so that I can reproduce legacy behaviour when validating.
30. As a researcher, I want each data stage (biallelic PASS, multiallelic plus mask, minor-allele-frequency and missingness filtered, linkage-pruned, bcf, vcf.gz, zarr, plink, per-group subsets) derived on demand, so that I never prepare them by hand.
31. As a researcher, I want named filter profiles per analysis with sensible defaults, so that I tune filters in one place.
32. As a researcher, I want PCA with scikit-allel2 and my filter profile, so that structure is computed reproducibly.
33. As a researcher, I want PCA restricted to configurable chromosomes or regions, so that inversions can be avoided.
34. As a researcher, I want PCA coordinates, loadings, scree plot and PC1-PC2 and PC3-PC4 plots by group, so that I can interpret structure.
35. As a researcher, I want automatic inversion karyotyping by PCA inside each declared region and a three-class split of PC1, so that no hand-chosen thresholds remain.
36. As a researcher, I want a per-sample karyotype table as an output, so that other analyses can stratify by karyotype.
37. As a researcher, I want local PCA (lostruct) with configurable window size, so that I can scan the genome for structural variation.
38. As a researcher, I want automatically detected outlier regions from local PCA, so that no manual window extraction is needed.
39. As a researcher, I want ADMIXTURE over a K range, many SNP subsets and replicates with cross-validation, so that the best K is chosen robustly.
40. As a researcher, I want ADMIXTURE subsets and run seeds derived from one global seed, so that results are reproducible.
41. As a researcher, I want cross-validation error plots and Q-matrix bar plots per K, so that I can read ancestry.
42. As a researcher, I want pong available as an optional module, so that I can still use it for run alignment.
43. As a researcher, I want pi, Watterson theta and Tajima's D in windows over callable sites per group and chromosome, so that diversity is comparable across groups.
44. As a researcher, I want boxplots of these statistics per group, so that I can compare groups visually.
45. As a researcher, I want Hudson Fst with block standard errors and z-scores for all contrasts, so that differentiation is tested properly.
46. As a researcher, I want doubleton sharing between groups with subsampling and a correct coverage threshold, so that recent shared ancestry is measured soundly.
47. As a researcher, I want runs of homozygosity per sample and FROH weighted by callable length, so that inbreeding is measured correctly.
48. As a researcher, I want LD decay per group with a permutation baseline, so that LD is corrected for sample-size effects.
49. As a researcher, I want GONE2 run with configurable parameters for each group, so that demographic history is estimated with the current tool.
50. As a researcher, I want GONE2 uncertainty from a block bootstrap over genomic blocks (default 100 replicates) with percentile intervals, so that sampling uncertainty is captured.
51. As a researcher, I want a cheaper mode using independent runs and a t-interval, so that I can get quick estimates.
52. As a researcher, I want warnings when bootstrap blocks are too short or too few, so that I do not trust a biased interval.
53. As a researcher, I want Ne plotted against generations or years, per group and overlaid for all groups, so that histories are comparable.
54. As a researcher, I want a panmixia test between group pairs by permuting group labels, so that the test actually has a valid null.
55. As a researcher, I want H12 in fixed SNP windows per group, so that I can detect sweeps.
56. As a researcher, I want XP-EHH, windowed Fst and Dxy for every contrast, so that I can detect selection between groups.
57. As a researcher, I want BayPass with one shared covariance matrix and contrast statistics for all pairs, so that inversions do not distort the scan.
58. As a researcher, I want selection outliers at configurable percentiles, XP-EHH peaks with minimum spacing, and nearest genes from snpEff, so that signals are annotated.
59. As a researcher, I want a report of the thresholds actually applied, so that results are interpretable.
60. As a researcher, I want gene lists per contrast and method, their union and a background list, so that I can submit them to enrichment web tools by hand.
61. As a researcher, I want haplotype-based analyses skipped with a clear message when my VCF is not phased, so that I know why they are missing.
62. As a researcher, I want one group-to-colour mapping used in every figure, so that groups look the same everywhere.
63. As a researcher, I want png and pdf figures at 900 dpi by default and configurable formats, so that figures are publication-ready.
64. As a researcher, I want every figure to have a data table beside it and no composite figures, so that I assemble figures myself.
65. As a researcher, I want one global seed from which every random step derives, so that any run can be repeated exactly.
66. As a researcher, I want each long run (GONE2 run, bootstrap replicate, ADMIXTURE run) to be its own job, so that interruptions resume where they stopped.
67. As a researcher, I want automatic retries with more memory after a memory failure, and a minimum fraction of successful replicates, so that large runs survive transient failures.
68. As a researcher, I want per-rule resource defaults in the config and a benchmark summary, so that I can tune use of my 28 cores and 256 GB.
69. As a researcher, I want a disk-space check at startup, so that large derived stages do not fill my disk mid-run.
70. As a researcher, I want data and results stored outside the repository, so that the repository stays small.
71. As a researcher, I want machine-specific paths in an untracked local config, so that I never commit them.
72. As a researcher, I want one documented command to run the pipeline with a local profile, so that I do not need wrapper scripts.
73. As a researcher, I want tools without conda builds (GONE2, ADMIXTURE) declared by path and checked at startup, so that missing binaries are caught early.
74. As a researcher, I want pinned conda environments per tool family, so that results do not drift with software updates.
75. As a researcher, I want a validation target comparing Moira outputs with my existing results, so that I know Moira reproduces trusted numbers.
76. As a researcher, I want comparisons classed as deterministic, stochastic or intentional divergence, so that each is judged by a suitable rule.
77. As a researcher, I want only a failed deterministic check to make validation fail, so that expected differences do not block me.
78. As a researcher, I want a register of intentional divergences with rationale, so that differences from my old results are documented.
79. As a researcher, I want optional AI-written draft reports from aggregated tables only, so that I get first-draft text without leaking sample data.
80. As a researcher, I want to choose the AI provider (Anthropic or Albert) with keys only in environment variables, so that secrets never reach the repository.
81. As a researcher, I want the pipeline to run normally without any AI key, so that AI is never a requirement.
82. As a researcher, I want AI outputs isolated with provenance files and excluded from validation, so that non-deterministic text never contaminates results.
83. As a researcher, I want an MCP server so Claude can validate the config, dry-run, list analysis states and read reports, so that I can steer Moira conversationally.
84. As a researcher, I want launching jobs from Claude to require an explicit config switch, so that nothing runs by accident.
85. As a researcher, I want every control call logged, so that I can audit what Claude did.
86. As a developer, I want a synthetic seeded dataset generated on demand, so that tests run quickly without private data.
87. As a developer, I want tests for the config schema, for the subtle pure functions and for full workflow runs, so that regressions are caught.
88. As a developer, I want a fake AI provider and in-memory MCP tests, so that no test calls a real API.
89. As a researcher, I want one offline HTML dashboard gathering the figures and tables of every enabled analysis, so that I can review a whole run in one place, like MultiQC for population genomics.
90. As a researcher, I want Stairway Plot 2 run per population group from a projected site frequency spectrum, with Ne-through-time figures, so that I get an SFS-based demographic history beside GONE2's LD-based one.
91. As a researcher, I want GONE2's robustness statistic G per generation with reliability thresholds, so that I know how far back each group's Ne trajectory can be trusted.

## Implementation Decisions

**Overall shape**
- One Snakemake workflow per dataset run: one dataset is named in the dataset config and results are grouped by dataset name, then category, then analysis. Standard Snakemake workflow layout, one rule file per category (preparation, structure, diversity, demography, selection), figure rules living with their analysis, rule names of the form category_analysis_step.
- Scripts only inside the pipeline (Python and R through the script mechanism); notebooks stay outside. No absolute paths in scripts. Wildcards: chromosome (autosomes), group, contrast. Scatter by chromosome only. Every rule declares threads and memory, writes a log and a benchmark.
- The repository holds code and config only; data, derived stages, scratch and results live in configurable directories outside it, with machine-specific values in an untracked local config. The dataset config is versioned.
- Entry point: a Snakemake profile for the local machine (28 cores, conda use, keep-going, 5 retries with memory multiplied by attempt) and one documented command.

**Dataset config and schema**
- Blocks: dataset name, paths, raw VCF(s) and `vcf.sites` (all or variants) and `phased`, optional phased VCF (`phased_vcf.files`), reference and optional annotation, sample metadata table and grouping column, optional exclusion list, optional rename table or regular expression, genome (chromosome list with types), named region sets, species parameters (mutation rate, recombination rate constant or map, generation time; no defaults), enabled analyses and optional modules, filter profiles, per-analysis parameters, figure options, resource defaults, tools (external binary paths), AI and control options, global seed.
- A schema validated before any run checks required fields, types and dependencies between analyses and parameters; it rejects API keys appearing in the config. Diploid organisms only.

**Population groups, contrasts and minimum group size**
- The sample metadata table is tab-separated with `code` as the only required column. Groups are the distinct values of the configured grouping column after exclusions. Contrasts are all ordered pairs written A_vs_B. A minimum group size (default 8) makes Fst, doubleton sharing, LD decay, GONE2, panmixia and selection analyses skip small groups with a message; pi, theta, Tajima's D and ROH run with a warning.

**Input check and preparation**
- An initial rule checks index, contig names and lengths against the reference index, sample presence, ploidy, phasing consistency, flags spanning alleles and indels (dropped), verifies an optional checksum manifest, and writes a report; it fails fast.
- Moira never connects to a cluster. Optional genotype-level filters (minimum quality and depth) are off by default.
- Derived stages per chromosome and on demand: sample subset; biallelic SNPs with PASS; multiallelic stage with mask for pi and theta; missingness and minor-allele-frequency filters; linkage pruning; formats bcf with index, bgzipped vcf with index, zarr, plink; per-group subsets. Filters are named profiles (for example pca, admixture, localpca) with defaults taken from the canonical methods and user overrides. Stages reused by two or more analyses are kept; single-use intermediates are temporary. A startup disk-space estimate warns when free space is short. Haplotype source, decided at start: an optional phased VCF (issue #30: used only at the raw VCF's biallelic PASS SNPs with the same alleles) or Moira's phased stage (never both), else the raw VCF when declared phased; the haplotype-based analyses are skipped otherwise.

**Callable-site mask**
- Derived from the all-sites VCF after exclusions: fraction of called genotypes at least 0.9 by default, mean site depth within 0.5 to 2.0 times the genome-wide median, PASS or missing filter. One mask per group (intra-group statistics: pi, theta, Tajima's D, ROH, LD decay, GONE2, H12) and one global mask (between-group and global analyses: Fst, Dxy, XP-EHH, BayPass, PCA, ADMIXTURE, local PCA). Stored as one indexed compressed interval file per chromosome and mask, computed in streaming per chromosome; consumed either to filter a VCF or as a boolean per-site array rebuilt on demand from the intervals and chromosome lengths. An optional external interval mask is intersected. With a variants-only VCF the external mask is required for callable lengths, otherwise a warning and chromosome-length denominators apply. Applied to every analysis by default with a per-analysis switch to turn it off.

**Structure**
- PCA: scikit-allel2, profile pca (minor allele frequency at least 0.05, missing at most 0.05, linkage pruning window 500, step 200, r-squared 0.1), 10 components, patterson scaler, no subsampling, chromosomes or regions configurable (autosomes by default). Outputs: coordinates, loadings, scree, PC1-PC2 and PC3-PC4 by group.
- Inversion karyotyping (optional module): PCA within each declared region, PC1 split into three classes by k-means (k=3), output a per-sample karyotype table usable for stratification by other rules.
- Local PCA (lostruct, R): windows of 1000 SNPs by default on a minor-allele-frequency-1% stage, two components per window, 10 MDS axes, one chromosome at a time; outputs MDS coordinates, genome-wide and scatter figures, automatically detected outlier regions. R only writes tables.
- ADMIXTURE (external binary): region set cut, minor allele frequency at least 1%, pruning 500/500/0.1, 10 random 100,000-SNP subsets, K from 1 to 5, 10 replicates with cross-validation; K range, subset count, subset size and replicates are parameters; all seeds derive from the global seed; outputs the cross-validation table, error plots and per-K Q bar plots of the best replicate. pong is an optional module in a separate environment.

**Diversity**
- Pi, Watterson theta and Tajima's D per group and chromosome in windows built on callable sites (default 20 kb) with scikit-allel2; the library's Tajima function is used.
- Fst: Hudson estimator with block jackknife standard error (default block length 10,000 variants), biallelic sites segregating in both groups, z-scores, all contrasts.
- Doubleton sharing: subsampling to the smallest group with a derived seed; coverage defined as at least 80% of individuals genotyped (an intentional correction of the legacy allele-count comparison).
- ROH: scikit-allel2 hidden Markov model with heterozygosity parameters 0.0015 and (0.0025, 0.01, 0.0015), transition 1e-6, minimum length 100 kb, on the group callable mask, one sample per job; FROH is total ROH length divided by callable length of the analysed regions (weighted).
- LD decay per group: window sizes 50 to 1600 SNPs with 2000 to 500 replicates, permutation baseline with 200 replicates, 200 log-spaced distance bins, minor allele frequency above 0.10 per group after a global minor-allele-frequency-0.10 filter; all values configurable.
- Named region sets let each analysis select regions; defaults are reproduced in the validation configuration.

**Demographic history**
- GONE2 (external binary): constant recombination rate from the species block, genotype type (default unphased diploids), 1,000,000 SNPs by default (seeded), minor-allele-frequency cut-off, structure option, threads per run and parallel runs configurable; input is the per-group stage restricted to a named region set.
- Uncertainty: default block bootstrap on contiguous genomic blocks of fixed physical size (default twice GONE2's maximum recombination distance given the recombination rate) treated as pseudo-chromosomes and drawn with replacement; 100 replicates, one seeded run each, plus a full-data point estimate from independent runs (10, median); percentile 2.5 and 97.5 intervals. Guards: warn if blocks are shorter than the maximum recombination distance; fall back to independent runs if fewer than 20 blocks. An alternative mode uses independent runs (default 30) with a mean and t-interval. Seeds derive from the global seed, group and replicate. True generation labels are used (the legacy output was shifted by one); the time axis is in years when a generation time is given. Outputs per group: replicate matrix, summary table, figure; plus an overlay of all groups.
- GONE2 robustness: G = n·√ϑ/Ne per generation (Santiago et al. 2020, supplementary section 11), with n the effective number of individuals from each run's statistics file, ϑ the number of SNP pairs per recombination bin, bins mapped to generations by g = round(1/(2c)) and summed when they coincide; computed on the independent full-data runs only (mean and t-interval in runs mode, median and percentiles of the point-estimate runs in bootstrap mode); thresholds 10 and 100 configurable; outputs a table with a reliability class and one figure per group (Ne on the left axis, G on the right, threshold lines). Reference method: the BLAG GONE2 robustness notebooks.
- Stairway Plot 2 (v2.2, Java; OpenJDK in the command-line environment, the tool installed at a pinned version by an initialisation rule with a marker): per population group on its callable mask (and region set if given), small groups skipped. Moira computes the site frequency spectrum with a hypergeometric projection to n chromosomes (default the largest n keeping at least 90% of the group's polymorphic sites; configurable); folded unless `input.vcf.ancestral` names the ancestral-allele INFO field, then unfolded (sites with a missing or inconsistent ancestral allele dropped and counted). L is the group's callable length. Defaults from the reference method: 67% training, 200 bootstrap inputs, breakpoints at the quartiles of nseq-1, all spectrum bins. Each training call is its own job with a seed derived from the global seed; the gather step requires the minimum success fraction and runs the Stairway summary. Requires the species mutation rate (per site per generation) and generation time. Outputs per group: spectrum table, Ne-through-time summary, figure (median and 95% interval, log-log, years), spectrum bar plot; plus an overlay of all groups. No validation reference.
- Panmixia test (replaces the legacy test): permute group labels across individuals (default 1000 permutations), compute the folded joint spectrum with scikit-allel2 and a chi-squared statistic against the panmictic expectation, compare with the observed statistic; a block bootstrap (500 kb blocks, 200 replicates) gives uncertainty on the observed statistic only; all group pairs; projections 80, 60 and 80 chromosomes as defaults. Outputs: summary table, null histogram, model-data comparison and residuals per pair.

**Selection**
- Phasing (optional module, spec #41, tickets #42-#46): SHAPEIT5 `phase_common` (native port, binary by path in `tools.shapeit5`, checked by its banner), every group sample together, one whole-chromosome run per chromosome on the unmasked raw biallelic stage with AC/AN filled, giving the phased stage (`stages/phased/`) that feeds the haplotype-based analyses; at least 50 samples (config refused otherwise); constant recombination rate turned into a linear map, or Moira's genetic map TSV (`chrom pos cM`) checked at start; missing calls restored after phasing; seeds derived from the global seed per chromosome, one thread by default for reproducibility; optional agreement check between two seeds; class B `switch_error` validation against a reference phase; per-chromosome run summary in the dashboard; only a SHAPEIT5 failure or a site-count mismatch fails the run.
- H12 in fixed windows of 1000 SNPs per group (minor allele frequency at least 0.01, phased data); XP-EHH per SNP with scikit-allel2 (minor allele frequency 0.05, minimum EHH 0.05, edges included); Hudson Fst and Dxy in windows of 1000 SNPs with step 500 (minor allele frequency 0.01) for all contrasts.
- BayPass (external binary, core model): one covariance matrix estimated once on a thinned genome-wide SNP set restricted to a named region set (by default the analysed chromosomes minus the declared inversions) and reused for every chromosome, each chromosome run in slices of consecutive SNPs (one job per slice, decided in ticket 22); contrast matrix generated from all group pairs; MCMC parameters in config (defaults 1000 samples, thinning 20, burn-in 5000, 20 pilot runs of length 500); seed derived from the global seed.
- Annotation (optional module): outliers at a configurable percentile (default 99) per statistic pooled over groups or contrasts; XP-EHH peaks with minimum spacing (default 200 kb); nearest gene by snpEff closest with a database built from the supplied annotation; three-method intersection; a report of applied thresholds.
- Gene lists for the manual enrichment step: per contrast and method, a three-way intersection, a union and a background list; one gene identifier per line, no header.

**Figures**
- Python only (matplotlib and seaborn) with a shared style module; two reference widths (89 mm, 183 mm); png and pdf at 900 dpi by default; Okabe-Ito based colour-blind-safe palette with one group-to-colour mapping written once and overridable; colour by the grouping column, optional marker shape by another column; display labels configurable; English labels; no title by default; a data table beside each figure; no composite figures.
- Results dashboard: one self-contained offline HTML page per dataset (figures embedded as PNG, inline style and script, no network request), built by default and switchable off; run overview, input check and mask summary, then one section per category and analysis with figures, tables (large ones linked), parameters used and register entries; validation, benchmark, pong and AI-draft sections only when present. Each analysis declares its dashboard entries.

**Execution**
- Snakemake is the only scheduler (28 cores, memory cap below total); per-rule-type defaults in config (bcftools and plink 4 threads, ADMIXTURE 4, GONE2 4 so 7 in parallel, BayPass 8, Python 1 to 4); no internal multiprocessing; each GONE2 run, bootstrap replicate and ADMIXTURE run is its own job; keep-going and 5 retries with memory growing per attempt; gather rules require a minimum fraction of successful replicates (default 0.9); benchmark summary after runs.

**Environments and tools**
- Conda environments: python-popgen (scikit-allel2 pinned from PyPI at 2.0.0 until 2.1 is published and tested, zarr 3.4.2, numpy 2.5.4, dask, pandas, scipy, matplotlib, seaborn on Python 3.14), r-lostruct (lostruct installed from GitHub at a pinned commit by an initialisation rule with a marker), cli-genomics (bcftools, htslib, plink 1.9, plink2, vcftools, snpEff, BayPass 3.1), plus Snakemake's own environment and a separate test environment. GONE2 and ADMIXTURE are external binaries declared by path and checked at startup. No rehh, dadi, easySFS, sgkit, plotly or kaleido.

**Validation**
- A validate target writes a report (analysis, class, status, maximum difference). Class A deterministic (numeric tolerance, default relative 1e-6; PCA up to axis sign): pi, theta, Tajima's D, Fst, H12, XP-EHH, windowed Fst and Dxy, local PCA MDS. Class B stochastic (statistical agreement, thresholds in config): ADMIXTURE optimal K and matched Q matrices, LD decay envelope, BayPass apart from the covariance matrix. Class C intentional divergence (no equality expected, qualitative comparison): doubleton coverage, weighted FROH, shared BayPass covariance, permutation panmixia test, GONE2 versus the legacy GONE1 results.
- A versioned per-dataset manifest maps analyses to reference files (paths configurable, never copied into the repository) and lists only reliable references. Only a failed class A check fails the target; the report is always written. A divergences register documents each intentional difference.

**AI layer (optional)**
- AI report module: after each category, aggregated tables only (never sample identifiers, coordinates, genotypes or individual metadata; group names only if allowed) go to the configured provider (Anthropic or Albert, OpenAI-compatible with user-supplied base URL and model); output is a draft marked as AI-generated with a provenance file (provider, model, prompt version, input hash, timestamp); never an input to other rules; regenerated only when inputs change or on request; budget limits in config; dry-run prints exactly what would be sent; disabled with a message when no key is present. Keys come only from environment variables.
- MCP server (optional module): stdio server exposing config validation, dry run, analysis state listing, report and log reading, and target launch; read-only by default, launching needs an explicit config switch, with core cap, no arbitrary shell, no result deletion and a log of every call.

**Seeds**
- One global seed; every random step (SNP subsets, ADMIXTURE runs, GONE2 runs, bootstrap draws, permutations, subsampling) derives its seed from it plus group, analysis and replicate identity.

## Testing Decisions

- A good test exercises external behaviour only: given a config and input files, which outputs appear, their shape and key values, and which errors are raised. It does not inspect rule internals or intermediate file formats unless they are part of the contract.
- Primary seam (the highest one, and the one to prefer): running the workflow through Snakemake on a small synthetic dataset, with config in and result files out. It covers every analysis except inversion karyotyping, with a dry run for each combination of enabled analyses. The synthetic dataset is simulated by a seeded script (3 groups of 10 diploids, 3 chromosomes of 5 Mb, phased, with a coverage-like depth layer so the callable mask can be derived), generated on demand in an untracked directory by a dedicated test environment, never committed.
- The same seam covers config validation (valid and invalid configs accepted or rejected with clear messages) and the AI layer (a fake provider replaces the real one; the MCP server is exercised in memory with an MCP client, including a snapshot of tool schemas). No test calls a real API; an optional live test is excluded by default and needs a key (Anthropic, or Albert otherwise).
- Narrow unit tests only for decision-rich pure logic that cannot be observed cheaply through the workflow: seed derivation, contrast generation, block resampling and block-size guards, doubleton coverage, weighted FROH, karyotype clustering on fabricated PC1 values, mask criteria.
- Validation against existing results is a separate, manual target and not part of the automated test suite.
- Prior art: none in this repository (it starts empty). The legacy exploratory notebooks and scripts serve as behavioural references through the validation target, not as test code.
- Tests run locally with pytest; there is no continuous integration for now.

## Out of Scope

- Automating enrichment and ortholog web portals (DAVID, DIOPT, Ensembl BioMart); only their input gene lists are produced.
- Composite or artwork figures.
- Downloading raw or validation data from public servers; Moira starts from a user-supplied raw VCF.
- Cluster or HPC scheduling inside Moira (the upstream pipeline is separate); sgkit.
- Demographic model inference (model fitting, AIC, likelihood-ratio tests, multi-population models); only the panmixia test is included.
- Phasing inside Moira (revisit when an ARM build of a phasing tool exists).
- Sex-chromosome analyses and non-diploid genomes.
- Continuous integration.

## Further Notes

- Rollout order: configuration schema, input check, preparation stages, callable mask, colours and figure style; then structure (smallest category, validates the preparation stages), diversity, the results dashboard, demography, selection, the karyotyping module, and finally the AI and MCP layers. A category is done when its synthetic-dataset test and, where references exist, its class A validation pass.
- Still open and deliberately unspecified: using several grouping columns at once, region-level scatter for very long chromosomes (BayPass alone runs slices of SNPs, decided in ticket 22), and using the karyotype table to stratify diversity and demography.
- Intentional divergences from the legacy results to record in the divergences register: doubleton coverage unit, weighted FROH, shared BayPass covariance matrix, permutation panmixia test, GONE2 versus GONE1, corrected generation labels, derived seeds, scikit-allel2 version, Stairway Plot spectrum projection (the reference method binned sites with missing genotypes by their raw count), GONE2 robustness generation mapping (approximation g = round(1/(2c)) for the diagnostic only).
- Parameter values listed as defaults come from the most recent legacy methods or from reasoned proposals accepted during decision sessions; the mask thresholds in particular should be recalibrated on real upstream data at the first run.
