# 04: Data stages and filter profiles

**What to build:** Every representation the analyses need is derived on demand from the raw VCF: sample subset, biallelic SNPs with PASS, multiallelic stage with mask, missingness and minor-allele-frequency filters, linkage pruning, bcf, bgzipped vcf, zarr, plink, and per-group subsets, driven by named filter profiles with defaults and user overrides.

**Blocked by:** 02 Groups, contrasts and input check; 03 Callable-site mask

**Status:** ready-for-agent

- [ ] Requesting a stage builds only what it needs and reuses stages shared by two or more analyses
- [ ] Single-use intermediates are temporary and shared stages are kept
- [ ] Profiles (for example pca, admixture, localpca) set minor allele frequency, missingness and pruning parameters and are overridable in config
- [ ] Optional genotype-level filters are off by default
- [ ] A startup disk-space estimate warns when free space is below the estimate
- [ ] Outputs on the synthetic dataset have the expected sample and site counts
