# Canonical methods for Demography

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: 03, 05
Assignee: loic (claimed by Claude session)

## Question

Pick canonical method for GONE2 and the dadi panmixia/demographic analyses: inputs, recombination/map assumptions, replicates/bootstraps, seeds, required outputs/figures.

## Comments

Resolution (grilling with the user, 2026-11-13; research in research/03-demography.md). All parameters below are editable in the Snakemake config file.
- GONE2 canonical (existing results come from a GONE1 pipeline of the bwambae project, so validation against them is qualitative: shape and order of magnitude of Ne trajectories, not numeric). Config exposes: -r from species.recombination_rate, -g (default 0, unphased diploids), -s (default 1,000,000 SNPs, seeded), -M, -x, number of replicates (default 30), threads per run, parallel runs. Seeds per run derive from the global seed. Input: per-group VCF/plink on the named region set `free`, replacing the unseeded plink thinning.
- Aggregation: mean and 95% t-interval across replicates per generation, true generation labels (legacy was off by one), each generation computed from the available runs (legacy dropped generations missing in any run); generation maximum for figures configurable (default 500); x axis in years when species.generation_time is set.
- OPEN follow-up decided by the user: a bootstrapping method on 100 replicates instead of 30 runs, to be designed from traces in /Users/loic/research/project/BLAG_Conklin (see the research ticket on bootstrapping and the grilling ticket after it). Until then the replicate count is a config parameter with 30 as default.
- dadi panmixia test: finding: the legacy null is a bootstrap of the observed statistic, so p is about 0.5 whatever the data (0.50-0.51 for all three pairs). New canonical test: permutation of group labels across individuals (default 1000), joint folded SFS computed with scikit-allel2, chi2 against the panmictic expectation; block bootstrap (500 kb, 200 replicates) kept only for uncertainty on the observed statistic; three group pairs (all contrasts) and projections 80/60/80 as config defaults; the legacy method stays reproducible in validation to show the gap.
- dadi scope: panmixia test only; demographic model inference (AIC, LRT, 3-population models) is out of scope.
- Outputs: GONE2: replicate-matrix CSV and summary CSV (Ne, CI) per group, one figure per group plus one overlay figure of all groups; panmixia: summary table (chi2, p, number of permutations), null-distribution histogram per pair, model-data comparison and residuals per pair. Groups below min_group_size (8) are skipped with a message for GONE2 and the panmixia test.
