# 18: GONE2 block bootstrap

**What to build:** A researcher gets GONE2 uncertainty from a block bootstrap and can choose it as the default mode.

**Blocked by:** 17 GONE2, independent-runs mode

**Status:** ready-for-agent

- [ ] Contiguous genomic blocks of fixed physical size (default twice the maximum recombination distance given the recombination rate) are drawn with replacement and renumbered as distinct chromosomes
- [ ] 100 replicates by default, one seeded run each, plus a full-data point estimate from independent runs (default 10, median); intervals are percentiles 2.5 and 97.5
- [ ] A warning is emitted if blocks are shorter than the maximum recombination distance, and bootstrap falls back to independent runs when fewer than 20 blocks
- [ ] Each group has its own random generator so results do not depend on group order
- [ ] `bootstrap` is the default value of the uncertainty option, `runs` remains selectable
