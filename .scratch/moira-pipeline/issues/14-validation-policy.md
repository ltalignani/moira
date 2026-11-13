# Validation policy against legacy results

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: none (09, 10, 11, 12 closed)
Assignee: loic (claimed by Claude session)

## Question

For each analysis: which legacy output is the reference, tolerance, how stochastic methods (ADMIXTURE, dadi, GONE2, ROH) are seeded/compared, and what counts as a pass.

## Comments

Resolution (grilling with the user, 2026-11-13; all five proposals accepted, with one correction: the validation material must not be framed around any particular study; the legacy transect project only illustrated the extent of the expected analyses, so everything below is dataset-generic):
- Three validation classes. A, deterministic: numeric comparison within tolerance (default relative 1e-6) for pi, theta, Tajima D, Fst, H12, XP-EHH, windowed Fst/Dxy, LocalPCA MDS and FROH apart from its definition change; PCA compared up to axis sign with per-component |correlation| close to 1. B, stochastic: statistical agreement (ADMIXTURE: same optimal K from cross-validation error and Q matrices compared after group matching; LD decay curves inside an envelope; BayPass apart from Omega); thresholds fixed at implementation time and stored in config. C, intentional divergence: no equality expected (corrected doubleton coverage, weighted FROH, shared BayPass Omega, permutation panmixia test, GONE2 versus GONE1 compared qualitatively).
- References stay where the legacy results live (large, unpublished), never copied into the repo. A versioned manifest `config/validation/<dataset>.yaml` maps each Moira analysis to its reference files (configurable paths), class and tolerances. A Snakemake target `validate` writes results/<dataset>/validation/report.tsv (analysis, class, status, maximum difference).
- Only reliable references are listed in the manifest (known-invalid legacy outputs are excluded, each exclusion explained in a note; the GONE generation labels get a documented +1 shift).
- `validate` fails (non-zero exit) only if a class A check fails; classes B and C produce warnings in the report. The report is always written, even on failure.
- A single register `docs/divergences.md` lists every intentional divergence with its rationale (doubleton coverage unit, FROH weighting, shared BayPass Omega, panmixia test, GONE2 versus GONE1, generation labels, derived seeds, scikit-allel2 version); class C lines of the report link to it.
