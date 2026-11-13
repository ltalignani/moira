# Research: bootstrapping traces in BLAG_Conklin

Status: closed
Type: wayfinder:research
Parent: ../MAP.md
Blocked by: none
Assignee:

## Question

Read-only. Inspect /Users/loic/research/project/BLAG_Conklin for traces of a bootstrapping approach for GONE/GONE2 (or LD-based Ne) with about 100 replicates instead of 30 independent runs: scripts, notebooks, notes, parameters, what is resampled (SNPs, chromosomes, individuals, blocks), seeds, aggregation (intervals), runtime. Also note how it relates to GONE2 options (-s, -S, -i, -x). Write findings to research/19-gone-bootstrap.md. No design decisions.

## Comments

Resolution: findings in research/19-gone-bootstrap.md. Key facts: the only bootstrap pipeline in BLAG_Conklin is for GONE1 (L. lapponica, top-100 scaffolds): generate_bootstrap_plink.py resamples the 100 pseudo-chromosomes with replacement (SNP order kept inside each), 100 replicates per population, one shared RNG seeded 42; per replicate the arithmetic mean of 30 unseeded GONE1 runs, then mean across the 100 replicate means with 2.5/97.5 percentiles as interval; GONE2 runs there use 30 independent unseeded runs (-g 0 -r 1.0) and no bootstrap; runtime estimates in the repo are inconsistent (about 7,200 h vs about 130 h); no paper cited; raw replicate folder is empty.
