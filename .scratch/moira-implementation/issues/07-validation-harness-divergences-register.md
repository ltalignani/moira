# 07: Validation harness and divergences register

**What to build:** A `validate` target compares Moira outputs with reference results the user supplies, classed deterministic, stochastic or intentional divergence, and a register documents each intentional divergence.

**Blocked by:** 06 PCA

**Status:** ready-for-agent

- [ ] A per-dataset manifest maps analyses to reference files (configurable paths, never copied) with class and tolerances
- [ ] Class A compares numerically with default relative tolerance 1e-6, PCA up to axis sign per component
- [ ] Class B and C produce statistical or qualitative comparisons and warnings only
- [ ] The target writes a report (analysis, class, status, maximum difference) even on failure and exits non-zero only when a class A check fails
- [ ] A divergences register lists each intentional divergence with its rationale and class C report lines link to it; demonstrated on PCA with a synthetic reference
