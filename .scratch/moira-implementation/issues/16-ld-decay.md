# 16: LD decay

**What to build:** A researcher gets LD decay curves per group corrected by a permutation baseline.

**Blocked by:** 04 Data stages and filter profiles; 05 Figure foundations

**Status:** ready-for-agent

- [ ] Window sizes 50 to 1600 SNPs with replicates 2000 to 500, permutation baseline 200 replicates, 200 log-spaced distance bins; minor allele frequency above 0.10 per group after a global 0.10 filter; all configurable
- [ ] Groups below the minimum size are skipped with a message
- [ ] Seeds derive from the global seed
- [ ] Outputs a curve table and a per-group figure
- [ ] The mask can be switched off for this analysis
