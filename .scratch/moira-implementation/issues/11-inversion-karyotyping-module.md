# 11: Inversion karyotyping module

**What to build:** For each inversion declared as a region, the workflow assigns every sample a karyotype automatically and writes a karyotype table other rules can use.

**Blocked by:** 06 PCA

**Status:** ready-for-agent

- [ ] PCA is computed within each declared region and PC1 is split into 3 classes by k-means (k=3)
- [ ] A per-sample karyotype table is an output; no hand-chosen thresholds exist
- [ ] Figures: PC1-PC2 in the region and a PC1 histogram showing the 3 classes
- [ ] With no inversion declared the module produces nothing and raises no error
- [ ] Unit tests on fabricated PC1 values check the classification
