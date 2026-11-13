# Canonical methods for Diversity

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: 02, 05
Assignee: loic (claimed by Claude session)

## Question

Pick canonical method/tool for pi, Fst, doubleton sharing, ROH/FROH and LD decay (vcftools vs scikit-allel), the accessibility handling, windows, and required outputs/figures.

## Comments

Resolution (grilling with the user, 2026-11-13; research in research/02-diversity.md). All parameters below are editable in the Snakemake config file; values given are defaults.
- Pi, Watterson theta, Tajima D: canonical = notebook 20251009 logic with scikit-allel2: windows built on accessible sites, per group and chromosome, default window 20 kb, Tajima D from the library function (not the hand computation). The vcftools pi version and calculate_Pi_*.py variants are dropped. No mask: warning, as decided earlier.
- Named region sets in the dataset config, each analysis picks one. The Cameroon config reproduces legacy values for validation: `free` (3L:15000000-41000000, 3R:1-37000000) and `ld_roh` (3L:5000000-41963435, 3R:1-53000000).
- Fst: canonical = fst_analysis_simple.py logic: Hudson Fst with block SE (blockwise_hudson_fst, default block length 10000 variants), biallelic sites segregating in both groups, z = Fst/SE, all contrasts. vcftools and sgkit versions dropped.
- Doubleton sharing: canonical = doubleton_sharing_analysis.py; subsampling to the smallest group with a seed derived from the global config seed; coverage corrected to 80% of individuals genotyped (legacy compared allele counts to individual counts, about 40%); this is an intentional divergence to flag in the validation policy ticket.
- ROH/FROH: roh_mhmm with defaults phet_roh=0.0015, phet_nonroh=(0.0025, 0.01, 0.0015), transition=1e-6, min_roh=100 kb, on the accessibility mask, one sample at a time in parallel (get_roh_optimized v2.0 logic). FROH redefined as total ROH length / accessible length of the analysed regions (weighted). Validate against the per-sample results in 2_Results/ag1000g/, not the "optimized" output (known wrong for Cameroon samples, cause undocumented).
- LD decay: canonical = 20251216_LD_decay_Cameroon.ipynb: window sizes 50-1600 SNPs with 2000-500 replicates, permutation baseline (200 replicates), 200 log-spaced distance bins, MAF > 0.10 per group after a global bcftools MAF >= 0.10; both filters kept, all values configurable.
- Small groups: `min_group_size` default 8; Fst, doubleton sharing and LD decay skip groups below it with a message; pi, theta, Tajima D and ROH are computed anyway with a warning.
- Required outputs (one figure per file): pi/theta/Tajima D boxplots per group; Fst heatmap + CSV (Fst, SE, z); doubleton heatmap + CSV; ROH per-sample table and FROH figure by group; LD decay curves per group + CSV.
