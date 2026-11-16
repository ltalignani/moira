# Execution strategy at scale

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: none
Assignee: loic (claimed by Claude session)

## Question

Decide how rules use the local machine (28 cores, 256 GB) on very large inputs: per-chromosome scatter limits, threads and mem_mb defaults per rule type, how many GONE2 runs in parallel versus threads per run, BayPass and ADMIXTURE parallelism, temporary versus kept intermediates (disk use of derived stages), resource caps configurable in the profile, and how to measure runtimes on one group at implementation time.

## Comments

Resolution (grilling with the user, 2026-11-13; all four proposals accepted, with one change: 5 attempts instead of 1):
- Scheduling: Snakemake distributes over 28 cores (`--cores 28`) with a memory cap (`--resources mem_mb=230000`); every rule declares `threads` and `mem_mb`. Defaults per rule type live in a `resources:` config block: bcftools and plink 4 threads, ADMIXTURE 4, GONE2 4 (so 7 runs in parallel), BayPass 8, Python scripts 1 to 4. No internal multiprocessing (per-sample ROH parallelism goes through Snakemake). A benchmark summary rule aggregates `benchmarks/` into a TSV to retune defaults after the first run.
- Scatter: per chromosome only (`{chrom}`). Region-level scatter for very long chromosomes stays in the fog, to open if a dataset justifies it. Exception decided in ticket 22: BayPass, with Omega fixed, runs each chromosome in slices of consecutive SNPs (one job per slice, a checkpoint splits the chromosome, a per-chromosome gather joins the slices).
- Disk: derived stages reused by at least two analyses are kept (biallelic BCF, per-group subsets, zarr, plink); single-use intermediates (concatenations, pruned VCFs before conversion) are `temp()`; derived stages go to `resources_dir`, scratch to `tmp_dir`; a startup disk-space check estimates need from input VCF size (factor in config) and warns if free space is lower.
- Resumability: each GONE2 run, bootstrap replicate and ADMIXTURE run is its own Snakemake job with its own output file; the profile sets `keep-going: true` and `retries: 5` with `mem_mb x attempt` to retry with more memory after an out-of-memory failure; gather rules require a minimum fraction of successful replicates (`min_success_fraction`, default 0.9) or fail with a message.
