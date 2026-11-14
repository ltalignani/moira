# 09: ADMIXTURE

**What to build:** A researcher can run ADMIXTURE over a K range with many SNP subsets and replicates and get cross-validation and ancestry figures, reproducibly.

**Blocked by:** 04 Data stages and filter profiles; 05 Figure foundations

**Status:** paused (needs-real-binary)

- [x] The external binary is checked at startup
- [x] Subsets (default 10 of 100,000 SNPs), replicates (default 10) and K range (default 1 to 5) are config parameters; all seeds derive from the global seed
- [x] Each run is its own job with its own output, so interrupted runs resume; the gather step requires a minimum fraction of successful runs
- [x] Outputs the cross-validation table, error plots and per-K Q bar plots of the best replicate
- [ ] Identical results on repeating with the same seed (checked with the stand-in binary only)

Note (2026-11-14): the real ADMIXTURE binary (osx-64 only) is not installed on the development machine; tests use the stand-in tests/bin/fake_admixture, which has ADMIXTURE's command line and output files. Run once with the real binary before relying on the results. The best replicate of a K is its run with the lowest cross-validation error.

Paused (2026-11-14): the user is porting ADMIXTURE to Apple Silicon; resume with the real binary once the port exists.
