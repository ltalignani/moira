# Map: Moira population-genomics pipeline

Label: wayfinder:map
Tracker: local markdown (.scratch/moira-pipeline/); tickets in issues/, blocking via `Blocked by:`.

## Destination

A working local Snakemake pipeline, repo "moira" at /Users/loic/moira, GENERIC for any population dataset (user supplies a sample metadata table like Metadata/samples.meta.txt), covering structure, diversity, demographic history and selection scans. Cameroon An. gambiae (Ag1000G phase 2 AR1) is the first dataset and the validation case against legacy results. Done when the way is clear: every decision needed before implementation is made.

## Notes

- Domain vocabulary: see ../../CONTEXT.md. French/English mix is fine; user writes French.
- Inputs read by configured absolute path from /Users/loic/research/project/Ag1000gCM_PopGen/SNP_analyses/{0_Data,Metadata}; start from existing data stages, no raw re-derivation.
- Local single machine: 28 cores, 256 GB RAM, macOS arm64, no scheduler. conda env per tool family via `conda:`.
- scikit-allel 2.1 (rc) is the Python library; sgkit was only tested and is discarded. GONE2 runs locally.
- Generality (decided 2026-11-13): Moira accepts any population type; the user provides a samples.meta.txt-style table and groups are derived from it. Cameroon-specific names, labels and the 250-sample filter are dataset config, not pipeline logic. Populations configured once, not per analysis. Per-analysis standalone figure rules, no composite figures.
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

## Not yet specified

- Multiple grouping columns at once. (Minimum group size: user experience is that groups under 8 samples are problematic for some tests; default threshold 8, how it is applied per test is decided in the canonical-method tickets.)
- Source of the raw VCF for the Cameroon validation dataset (see VCF preparation ticket).
- Execution strategy at scale (84 GB BCF, per-chromosome scatter, threads/memory per rule).
- Rule for generating DAVID/ortholog input gene lists and its hand-off format.
- Secrets handling, logging and testing of the AI layer (depends on the AI-integration ticket).
- Handling inversions (2La, 2Rb) as covariates/masks in diversity and demography (optional module).
- Test strategy on a small subset / dry-run, and rollout order of categories.
- Figure rule conventions (formats, styling) shared across categories.

## Out of scope

- Automating DAVID, DIOPT, Ensembl BioMart (manual web portals); only their input gene lists are produced.
- Composite/artwork figures (10_Artwork).
- Downloading raw data from public servers; Moira starts from a user-supplied raw VCF.
- Cluster/HPC scheduling; sgkit.
