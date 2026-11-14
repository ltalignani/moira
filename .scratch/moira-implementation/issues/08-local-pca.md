# 08: Local PCA

**What to build:** A researcher can scan the genome for structural variation with local PCA and get MDS tables, figures and automatically detected outlier regions.

**Blocked by:** 04 Data stages and filter profiles; 05 Figure foundations

**Status:** ready-for-agent

- [ ] lostruct is installed by an initialisation rule at a pinned commit with a marker file in a dedicated R environment
- [ ] Windows of 1000 SNPs by default (configurable), 2 components per window, 10 MDS axes, one chromosome at a time
- [ ] R writes tables only; figures are drawn in Python: MDS along the genome and MDS scatter
- [ ] Outlier regions are detected automatically without manual thresholds
- [ ] Runs on the synthetic dataset and is rerun without reinstalling
