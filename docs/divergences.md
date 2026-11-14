# Register of intentional divergences

Where Moira deliberately differs from the existing exploratory analyses it is
validated against. A comparison in the validation manifest of class C must cite
one of these ids; the validation report links to it. Each entry: what differs,
why, and how the two are compared instead of numerically.

## doubleton-coverage
**What:** coverage for doubleton sharing is "at least 80% of individuals genotyped" instead of the legacy allele-count comparison. **Why:** the legacy threshold compared units that cannot be compared (allele counts vs individuals). **Compare:** qualitatively (same ranking of group pairs).

## doubleton-bootstrap-se
**What:** the standard error of doubleton sharing comes from a bootstrap over individuals instead of the standard error of the mean over pairs of individuals. **Why:** pairs share individuals, so they are not independent and the legacy SEM understated the uncertainty. **Compare:** same means; Moira's standard errors are expected to be larger.

## weighted-froh
**What:** FROH = total ROH length / callable length of the analysed regions. **Why:** the legacy value divided by a length that ignored the callable mask. **Compare:** per-sample correlation, expected offset.

## shared-baypass-covariance
**What:** one covariance matrix (Omega) estimated once on a thinned genome-wide set and reused per chromosome. **Why:** per-chromosome matrices were dominated by an inversion. **Compare:** correlation of contrast statistics.

## permutation-panmixia
**What:** the panmixia test permutes group labels to build its null. **Why:** the legacy bootstrap "null" was degenerate (p of 0.50 regardless of data). **Compare:** direction of the conclusion only.

## gone2-vs-gone1
**What:** GONE2 replaces the GONE1 results of an earlier project. **Why:** current tool, different algorithm. **Compare:** shape and order of magnitude of the Ne trajectories.

## generation-labels
**What:** true generation labels are used on the time axis. **Why:** the legacy output was shifted by one generation. **Compare:** trajectories after a one-generation shift.

## derived-seeds
**What:** every random step derives its seed from one global seed. **Why:** legacy runs were unseeded or inconsistently seeded. **Compare:** statistical agreement, never equality.

## scikit-allel2-version
**What:** Moira pins scikit-allel2 2.0.0 (PyPI) while legacy notebooks ran other builds. **Why:** reproducibility until 2.1 is published and tested. **Compare:** numerical agreement within tolerance expected; differences are reported, not failed.
