# 23: Selection annotation and gene lists

**What to build:** A researcher gets annotated selection signals and gene lists ready for a manual enrichment step.

**Blocked by:** 20 H12; 21 XP-EHH, windowed Fst and Dxy; 22 BayPass

**Status:** ready-for-agent

- [ ] Outliers use a configurable percentile (default 99) per statistic pooled over groups or contrasts; XP-EHH peaks use a minimum spacing (default 200 kb)
- [ ] The snpEff database is built from the supplied annotation and the nearest gene is found with the closest tool
- [ ] A report records the thresholds actually applied; a three-method intersection is produced
- [ ] Gene lists: one per contrast and method, a three-way intersection, a union and a background list, one identifier per line with no header
- [ ] The module is off unless enabled and an annotation is supplied
