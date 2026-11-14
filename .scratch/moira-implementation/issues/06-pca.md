# 06: PCA

**What to build:** A researcher can run PCA on the chosen chromosomes or regions with the pca filter profile and get coordinates, loadings and figures by group.

**Blocked by:** 04 Data stages and filter profiles; 05 Figure foundations

**Status:** ready-for-agent

- [ ] Uses scikit-allel2 with 10 components, patterson scaler and no subsampling; defaults minor allele frequency >= 0.05, missing <= 0.05, pruning 500/200/0.1
- [ ] Chromosomes or regions are configurable, autosomes by default
- [ ] Outputs coordinates, loadings, scree plot, PC1-PC2 and PC3-PC4 by group, each with a data table
- [ ] Planted group structure in the synthetic dataset is visible on PC1 or PC2
- [ ] Deterministic across repeated runs
