# 01: Scaffold, config schema and synthetic dataset

**What to build:** A researcher can point the workflow at a dataset config and get either a successful dry run or an immediate, clear error. The workflow follows the standard layout with a local profile (28 cores, conda, keep-going, 5 retries with memory growing per attempt), pinned conda environments for python-popgen and cli-genomics plus a separate test environment, a startup check of external binaries declared by path, and a generator that simulates a small seeded synthetic dataset (3 groups of 10 diploids, 3 chromosomes of 5 Mb, phased, with a depth layer) on demand into an untracked directory.

**Blocked by:** None (can start immediately)

**Status:** ready-for-agent

- [ ] A dry run on a valid synthetic dataset config succeeds with no analysis enabled
- [ ] Invalid configs (missing field, wrong type, enabled analysis lacking a required species parameter, API key present in the config) are rejected before any job runs, with a message naming the problem
- [ ] Missing or non-responding external binaries are reported at startup
- [ ] The synthetic dataset is regenerated identically from the same seed and is never committed
- [ ] Tests run with pytest and a README documents the single run command
