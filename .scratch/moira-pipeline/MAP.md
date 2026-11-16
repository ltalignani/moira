# Map: Moira population-genomics pipeline

Label: wayfinder:map
Tracker: local markdown (.scratch/moira-pipeline/); tickets in issues/, blocking via `Blocked by:`.

## Destination

A working local Snakemake pipeline, repo "moira" at /Users/loic/moira, GENERIC for any population dataset (user supplies a sample metadata table like Metadata/samples.meta.txt), covering structure, diversity, demographic history and selection scans. Moira is validated against the results of the existing exploratory analyses (reference results), which only served to show the extent of the analyses expected; they are not part of Moira's identity. Done when the way is clear: every decision needed before implementation is made.

## Notes

- Domain vocabulary: see ../../CONTEXT.md. French/English mix is fine; user writes French.
- Inputs read by configured absolute path from /Users/loic/research/project/Ag1000gCM_PopGen/SNP_analyses/{0_Data,Metadata}; start from existing data stages, no raw re-derivation.
- Local single machine: 28 cores, 256 GB RAM, macOS arm64, no scheduler. conda env per tool family via `conda:`.
- scikit-allel 2.1 (rc) is the Python library; sgkit was only tested and is discarded. GONE2 runs locally.
- Generality (decided 2026-11-13): Moira accepts any population type; the user provides a samples.meta.txt-style table and groups are derived from it. Dataset-specific names, labels and sample filters are dataset config, not pipeline logic. Populations configured once, not per analysis. Per-analysis standalone figure rules, no composite figures.
- Legacy results in each 2_Results/ are validation ground truth.
- Research findings are files in research/ (repo is not under git, so no research branches).
- AI integration (added 2026-11-13): the user wants Moira to integrate an AI via an API key and to be controllable via Claude; scope is decided in the AI-integration ticket.
- Plan, don't do: no pipeline code in this map except task tickets.

## Decisions so far

- [Inventory data stages and data cleaning](issues/05-inventory-data-stages.md): 250 CMgam samples; bcf has 5 arms, but accessibility/phased/multiallelic stages are empty and group labels are inconsistent (details in research/05-data-stages.md)
- [Inventory legacy Demography analyses](issues/03-inventory-demography.md): latest dadi panmixia run is the pairwise 3R script; existing GONE results look like GONE1 (not GONE2) from the bwambae project; several dadi notebooks broken (research/03-demography.md)
- [Inventory legacy Structure analyses](issues/01-inventory-structure.md): newest LocalPCA = 10k maf01 run; PCA has 2025 (with inversions) and 2026 (chrom3) versions; ADMIXTURE K=1..5 x 10 subsets x 10 reps, unseeded (research/01-structure.md)
- [Inventory legacy Selection analyses](issues/04-inventory-selection.md): intra-pop H12 on haplotype zarr, XP-EHH via scikit-allel (latest) plus rehh variants, BayPass seed 42 but inputs missing, no producer script for DAVID gene lists (research/04-selection.md)
- [Inventory legacy Diversity analyses](issues/02-inventory-diversity.md): pi/Tajima D 20251009 full genome, Fst via fst_analysis_simple.py (vcftools output all zeros, sgkit discarded), ROH/LD decay 20251216 versions; population sizes and 3R extent inconsistent (research/02-diversity.md)
- [Population groups: shape of config/populations.yaml](issues/07-population-groups-config.md): generic pipeline; groups from a user samples.meta.txt-style table (id column `code`, grouping column in config), all pairwise contrasts, karyotype groups are computed outputs
- [Audit local toolchain and install Snakemake](issues/06-toolchain-audit.md): Snakemake 9.27.1 installed in conda env moira-snakemake; GONE2 v2.0 works; ADMIXTURE/SHAPEIT only osx-64, easySFS and lostruct not packaged, scikit-allel2 is on PyPI (2.0.0, 2.1.0rc1)
- [VCF preparation stages and derived data](issues/16-vcf-preparation-stages.md): raw VCF in (indexed, phased declared, no phasing in Moira), per-chromosome derived stages on demand with named filter profiles; raw VCFs come from an upstream IFB pipeline
- [Species-agnostic configuration and optional modules](issues/17-species-agnostic-config.md): genome block with typed chromosomes (autosomes default), species block without defaults, explicit analyses list, inversions as declared regions, GFF3 to snpEff, schema-validated config, diploid only
- [Repo layout and rule conventions for Moira](issues/08-repo-layout.md): standard Snakemake layout, one rules file per category, scripts only, one dataset per run, data outside repo, wildcards chrom/group/contrast, local profile
- [Canonical methods for Structure](issues/09-canonical-structure.md): PCA = 2026 allel2 version as config profile (3L/3R for Anopheles), automatic k-means karyotyping as optional module, LocalPCA 1000-SNP windows, ADMIXTURE with global seed and optional pong; all parameters in config
- [Canonical methods for Diversity](issues/10-canonical-diversity.md): scikit-allel2 windowed pi/theta/Tajima D, Hudson block Fst, doubletons with corrected coverage, roh_mhmm with weighted FROH, LD decay 20251216; named region sets, min_group_size 8, all parameters in config
- [Canonical methods for Demography](issues/11-canonical-demography.md): GONE2 with config-driven parameters (qualitative validation vs GONE1), mean + t-interval with corrected generations, new permutation-based dadi panmixia test replacing a degenerate bootstrap null, bootstrap on 100 replicates still to be designed
- [Research: bootstrapping traces in BLAG_Conklin](issues/19-research-gone-bootstrap-traces.md): only a GONE1 chromosome-block bootstrap exists (100 pseudo-chromosomes resampled, 100 replicates, mean of 30 runs per replicate, percentile interval); no GONE2 bootstrap, no paper cited (research/19-gone-bootstrap.md)
- [Canonical methods for Selection](issues/12-canonical-selection.md): H12 1000-SNP windows, scikit-allel XP-EHH and Hudson Fst/Dxy, BayPass with one shared Omega, percentile outliers + snpEff closest, gene lists for the manual DAVID stage; rehh/diploSHIC dropped
- [Conda environments per tool family](issues/13-env-split.md): python-popgen / r-lostruct / cli-genomics envs with exact pins, scikit-allel2 pinned to 2.0.0 for now, GONE2 and ADMIXTURE as config-declared external binaries, lostruct installed at a pinned GitHub commit
- [Validation policy against legacy results](issues/14-validation-policy.md): classes A deterministic / B stochastic / C intentional divergence, generic per-dataset manifest with reliable references only, `validate` target failing only on class A, divergences register in docs/divergences.md
- [Role of AI in Moira (API key and control via Claude)](issues/15-ai-integration.md): optional MCP server (read-only by default, run behind control.allow_run), optional ai_report module sending aggregates only, providers anthropic or albert via ANTHROPIC_API_KEY / ALBERT_API_KEY env vars, outputs isolated with provenance files
- [GONE2 bootstrapping on 100 replicates](issues/20-gone-bootstrap-method.md): block bootstrap on fixed-size genomic blocks used as pseudo-chromosomes, 100 replicates x 1 seeded run plus a full-data point estimate, percentile interval, `runs` mode kept as fallback, guards on block size and block count
- [Figure rule conventions](issues/21-figure-conventions.md): png+pdf at 900 dpi, Python-only drawing with a shared style module, one colour-blind-safe group palette written to colors.tsv, color_by/shape_by/groups.labels in config, no titles or composites by default
- [Test strategy and rollout order](issues/22-test-strategy-and-rollout.md): seeded msprime synthetic dataset generated on demand, four test levels, fake AI provider and in-memory MCP tests (live test with Anthropic or Albert key, off by default), rollout prep > structure > diversity > demography > selection > karyotyping > AI, no CI yet
- [Execution strategy at scale](issues/23-execution-strategy.md): Snakemake-only parallelism on 28 cores with per-rule-type resource defaults in config, per-chromosome scatter, shared stages kept and single-use ones temp(), disk check at startup, one job per run with keep-going and 5 retries growing memory
- [Compatibility with the upstream IFB pipeline output](issues/24-upstream-vcf-compatibility.md): upstream VCFs contain all sites (variants-only still accepted via vcf.sites), optional genotype filters and sample renaming, no cluster connection with optional checksums, fail-fast input check with report
- [Callable-site mask derived from an all-sites VCF](issues/25-callable-mask-derivation.md): per-site criteria (called fraction 0.9, depth 0.5-2.0x median, PASS), one mask per group and one global, streamed per-chromosome tabix BED, applied to all analyses with per-analysis opt-out, optional external mask intersected

## Not yet specified

- Multiple grouping columns at once. (Minimum group size: groups under 8 samples are problematic for some tests; default threshold 8, applied per test as decided in the canonical-method tickets.)
- Region-level scatter for very long chromosomes (open if a dataset justifies it; BayPass alone runs slices of SNPs, decided in ticket 22).
- Handling inversions (2La, 2Rb) as stratification of diversity and demography using the computed karyotype table (optional module).

## Out of scope

- Automating DAVID, DIOPT, Ensembl BioMart (manual web portals); only their input gene lists are produced.
- Composite/artwork figures (10_Artwork).
- Downloading raw or validation data from public servers; Moira starts from a user-supplied raw VCF ([ticket closed as out of scope](issues/18-download-validation-inputs.md): the upstream IFB VCFs hold all sites, so Moira derives its own callable mask).
- Cluster/HPC scheduling inside Moira (the upstream IFB pipeline is separate); sgkit.
- Demographic model inference with dadi (AIC, LRT, multi-population models); only the panmixia test is in scope.
- Phasing inside Moira; revisit if SHAPEIT5 gets an ARM port.
- Sex-chromosome analyses (X/Y) and non-diploid genomes; autosomes only for now, a sex-chromosome module would be a fresh effort.
