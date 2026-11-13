# Test strategy and rollout order

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: none
Assignee: loic (claimed by Claude session)

## Question

Decide how Moira is tested and in what order the categories are implemented: a tiny synthetic or subsetted dataset for smoke tests and `snakemake --dry-run`, unit tests of the extracted scripts, config-schema tests, a mock provider for the AI layer and tests of the MCP tool schemas, where tests run (local only, pytest plus Snakemake), and which category is implemented first given the dependencies (VCF preparation, structure, diversity, demography, selection, validation, AI).

## Comments

Resolution (grilling with the user, 2026-11-13; all five proposals accepted, with one addition on Q3):
- Test dataset: synthetic, simulated by a seeded script (msprime): 3 groups of 10 diploids, 3 chromosomes of 5 Mb, phased, with an accessibility mask; generated on demand into `.test/` (never committed) by a separate `test` conda environment (msprime, pytest). Covers every analysis except inversion karyotyping, which is tested separately with unit tests on fabricated PC1 coordinates.
- Test levels: (1) config schema with valid and invalid configs; (2) unit tests of functions extracted from scripts (seed derivation, contrast generation, block resampling, doubleton coverage, weighted FROH, karyotype k-means); (3) full Snakemake run on the synthetic dataset plus `--dry-run` for every combination of enabled analyses; (4) validation against legacy references via the `validate` target, run by hand. Levels 1 to 3 run with `pytest`.
- AI layer tests: a fake provider (local class returning fixed text) for `ai_report`; the MCP server tested in memory with an MCP client, including a snapshot test of tool schemas; no real API call in tests. A live test exists but is excluded by default (pytest marker) and needs a key: either ANTHROPIC_API_KEY, or ALBERT_API_KEY otherwise.
- Rollout order: (1) config schema, VCF preparation stages, colours and figure style; (2) structure (PCA, ADMIXTURE, LocalPCA); (3) diversity; (4) demography (GONE2 and bootstrap, panmixia); (5) selection (H12, XP-EHH, Fst/Dxy, BayPass, annotation); (6) karyotyping module and karyotype table; (7) AI and MCP last. Validation accompanies each category. A category is done when its synthetic test and, where references exist, its class A validation pass.
- Continuous integration: none for now (ADMIXTURE and GONE2 are local macOS binaries, absent from GitHub Actions Linux runners); tests run locally with pytest; revisit if Moira is published.
