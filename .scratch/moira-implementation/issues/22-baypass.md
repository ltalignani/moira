# 22: BayPass

**What to build:** A researcher gets BayPass statistics with a covariance matrix that is not distorted by inversions.

**Blocked by:** 04 Data stages and filter profiles; 05 Figure foundations

**Status:** ready-for-agent

- [ ] The external binary is checked at startup
- [ ] One covariance matrix is estimated once on a thinned genome-wide SNP set restricted to a named region set (thinning in config) and reused for every chromosome
- [ ] The contrast matrix is generated from all group pairs; the seed derives from the global seed; MCMC parameters (defaults 1000 samples, thinning 20, burn-in 5000, 20 pilot runs of length 500) are configurable
- [ ] Outputs XtX per chromosome and contrast statistics per contrast with figures
- [ ] The shared matrix is recorded in the divergences register
