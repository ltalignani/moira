# 15: Runs of homozygosity and FROH

**What to build:** A researcher gets runs of homozygosity per sample and FROH weighted by callable length.

**Blocked by:** 04 Data stages and filter profiles; 05 Figure foundations

**Status:** ready-for-agent

- [ ] Hidden Markov model with heterozygosity 0.0015 and (0.0025, 0.01, 0.0015), transition 1e-6, minimum length 100 kb, all configurable
- [ ] Each sample is its own job; the group callable mask is used
- [ ] FROH is total ROH length divided by callable length of the analysed regions
- [ ] Outputs a per-sample table and a FROH figure by group
- [ ] The weighting is recorded in the divergences register
