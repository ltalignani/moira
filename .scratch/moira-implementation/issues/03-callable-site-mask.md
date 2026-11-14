# 03: Callable-site mask

**What to build:** From an all-sites VCF the workflow derives, per chromosome and in streaming, a callable-site mask per group and a global mask, optionally intersected with an external mask, and exposes it both as a VCF filter and as a boolean per-site array.

**Blocked by:** 02 Groups, contrasts and input check

**Status:** done

- [x] Sites are callable when called fraction >= 0.9, mean depth within 0.5 to 2.0 times the genome-wide median, and FILTER is PASS or missing; all thresholds are config parameters
- [x] One mask per group and one global mask are produced, computed after sample exclusion
- [x] An optional external mask is intersected; with a variants-only VCF and no external mask a warning is emitted and chromosome length is used
- [x] The mask can be switched off per analysis
- [x] On the synthetic dataset the mask matches the known simulated callable sites

**Decision (user, 2026-11-14):** the depth median is computed over the whole genome separately for each sample set (per group for group masks, over all samples for the global mask).
