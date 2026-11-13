# Inventory legacy Structure analyses

Status: closed
Type: wayfinder:research
Parent: ../MAP.md
Blocked by: none
Assignee:

## Question

For 2_LocalPCA, 3_PCA and 4_ADMIXTURE under SNP_analyses/1_Analyses/: list every script/notebook version, the tool and library each uses, input data stage, output files, parameters (K range, window size, LD pruning, MAF), randomness/seeds, and which version looks most recent/complete. Write findings to research/01-structure.md. No decisions.

## Comments

Resolution: findings in research/01-structure.md. Key facts: LocalPCA (lostruct, R) has 3 runs, newest is 10k SNP windows on maf01 BCF, k=2, MDS=10, unseeded; PCA (scikit-allel) newest notebooks are the 2026-11 pair (chrom3 3L+3R, MAF>=0.05, missing<=5%, LD 500/200/r2 0.1) but output names mismatch, while 20250717 is the most complete (adds 2La/2Rb inversions); ADMIXTURE (admixture 1.3.0) newest is 20250829_CVE_Admixture.ipynb: K=1..5, 10 SNP subsets x 10 replicates, CV, unseeded; READMEs reference nonexistent scripts, hard-coded paths and R versions differ.
