# 17: GONE2, independent-runs mode

**What to build:** A researcher gets Ne trajectories per group from GONE2 using independent seeded runs.

**Blocked by:** 04 Data stages and filter profiles; 05 Figure foundations

**Status:** ready-for-agent

- [ ] The external binary is checked at startup; recombination rate comes from the species block, genotype type, SNP count (default 1,000,000, seeded), minor-allele-frequency cut-off, structure option, threads per run and parallel runs are configurable
- [ ] Each run is its own job with a seed derived from the global seed, group and run number; the gather step requires a minimum fraction of successful runs
- [ ] Aggregation per generation is the mean with a 95% t-interval, using true generation labels
- [ ] The time axis is in years when a generation time is given
- [ ] Outputs the replicate matrix, summary table, one figure per group and an overlay of all groups
