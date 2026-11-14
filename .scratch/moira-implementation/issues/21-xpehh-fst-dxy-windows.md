# 21: XP-EHH, windowed Fst and Dxy

**What to build:** A researcher gets XP-EHH, windowed Fst and Dxy for every contrast.

**Blocked by:** 04 Data stages and filter profiles; 05 Figure foundations

**Status:** ready-for-agent

- [ ] XP-EHH per SNP with scikit-allel2 (minor allele frequency 0.05, minimum EHH 0.05, edges included); skipped with a message on unphased input
- [ ] Hudson Fst and Dxy in windows of 1000 SNPs with step 500 (minor allele frequency 0.01); all parameters configurable
- [ ] Uses the global mask
- [ ] Outputs tables and one genome-wide figure per statistic and contrast
