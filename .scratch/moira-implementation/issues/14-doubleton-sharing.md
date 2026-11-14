# 14: Doubleton sharing

**What to build:** A researcher gets doubleton sharing between groups using a correct coverage definition.

**Blocked by:** 04 Data stages and filter profiles; 05 Figure foundations

**Status:** ready-for-agent

- [ ] Groups are subsampled to the smallest group with a seed derived from the global seed
- [ ] Coverage requires at least 80% of individuals genotyped (not allele counts)
- [ ] Groups below the minimum size are skipped with a message
- [ ] Outputs a pairwise table and heatmap with a data table
- [ ] The coverage rule is recorded in the divergences register
