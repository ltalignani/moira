# 24: Benchmark summary and resource tuning

**What to build:** After a run, a researcher gets a summary of runtimes and memory per rule type to retune defaults.

**Blocked by:** 06 PCA

**Status:** ready-for-agent

- [ ] Per-rule benchmark files are aggregated into one table
- [ ] Resource defaults per rule type live in config and can be changed without code edits
- [ ] A rule whose job fails for memory is retried with more memory up to 5 attempts
