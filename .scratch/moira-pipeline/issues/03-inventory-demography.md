# Inventory legacy Demography analyses

Status: closed
Type: wayfinder:research
Parent: ../MAP.md
Blocked by: none
Assignee:

## Question

For 9_Demography (GONE/GONE2, 0_Data/GONE inputs) and 5_DADI_Panmixia_test (easySFS, dadi, panmixia tests; ignore old/ 2014-2016 unless relevant): list scripts, tools, inputs (SFS, recombination rate, genetic map), parameters, outputs, seeds, bootstraps, runtime. Write to research/03-demography.md.

## Comments

Resolution: findings in research/03-demography.md. Key facts: latest dadi run is panmixia_test_cameroon_pairwise.py (p 0.50-0.51 for 3 pairs, 200 block bootstraps of 500 kb, 3R, folded, no seed); existing Ag1000g GONE outputs appear to come from a GONE1 shell pipeline (cMMb=2.4, REPS=40) living in the sibling bwambae project, not from GONE2 (unconfirmed); a GONE2 batch script exists only for another species (An_farauti, /Users/loic/GONE2/gone2, CLI flags); GEN labels are off by one; several dadi notebooks are dead or broken; raw VCF/accessibility inputs are missing.
