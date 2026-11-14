# 12: Pi, theta and Tajima's D

**What to build:** A researcher gets windowed pi, Watterson theta and Tajima's D per group and chromosome computed over callable sites.

**Blocked by:** 04 Data stages and filter profiles; 05 Figure foundations

**Status:** ready-for-agent

- [ ] Windows are built on the group callable mask (default 20 kb, configurable); the library's Tajima function is used
- [ ] Without a mask a warning is emitted and chromosome length is the denominator
- [ ] Small groups are computed with a warning
- [ ] Outputs per-group window tables and boxplots per group
- [ ] Statistics on the synthetic dataset agree with the simulation's expectations
