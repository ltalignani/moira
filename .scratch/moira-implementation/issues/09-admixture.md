# 09: ADMIXTURE

**What to build:** A researcher can run ADMIXTURE over a K range with many SNP subsets and replicates and get cross-validation and ancestry figures, reproducibly.

**Blocked by:** 04 Data stages and filter profiles; 05 Figure foundations

**Status:** ready-for-agent

- [ ] The external binary is checked at startup
- [ ] Subsets (default 10 of 100,000 SNPs), replicates (default 10) and K range (default 1 to 5) are config parameters; all seeds derive from the global seed
- [ ] Each run is its own job with its own output, so interrupted runs resume; the gather step requires a minimum fraction of successful runs
- [ ] Outputs the cross-validation table, error plots and per-K Q bar plots of the best replicate
- [ ] Identical results on repeating with the same seed
