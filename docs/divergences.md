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
**What:** FROH = callable bases inside ROH / callable bases of the analysed regions, summed over chromosomes (one ratio per sample). **Why:** the legacy value averaged per-region values whose lengths ignored the callable mask, so numerator and denominator were not measured on the same bases. **Compare:** per-sample correlation, expected offset.

## roh-missing-genotypes
**What:** a sample's missing genotypes are inaccessible to the ROH model instead of being read as homozygous. **Why:** the legacy call let missing data look like long homozygous stretches. **Compare:** per-sample FROH correlation; Moira expected lower where missingness is high.

## ld-permutation
**What:** the LD decay baseline shuffles the individuals of each SNP of a copied window with a derived seed. **Why:** the legacy np.roll(row, j) on a view kept linkage between SNPs whose ranks differ by a multiple of the group size (groups under 30 individuals) and modified the genotypes reused by later baseline windows. **Compare:** curve shape (class B envelope); Moira's baseline is expected lower in small groups.

## ld-missing-genotypes
**What:** each LD pair is computed on the individuals genotyped at both SNPs. **Why:** the legacy Rogers-Huff call read missing genotypes (-1) as allele counts. **Compare:** curve shape; differences grow with missingness.

## shared-baypass-covariance
**What:** one covariance matrix (Omega) estimated once on a thinned genome-wide set (in `params.baypass.omega_region_set`, or the analysed chromosomes minus the declared inversions) and reused for every chromosome, each cut into slices of SNPs run with Omega fixed. **Why:** per-chromosome matrices were dominated by an inversion. **Compare:** correlation of contrast statistics.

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

## gone2-g-generation-mapping
**What:** the robustness statistic G maps each recombination bin c of GONE2's _d2 file to generation round(1/(2c)) and sums the SNP pairs of bins mapped to the same generation. **Why:** GONE2's inference has no one-to-one bin-to-generation correspondence (every bin informs every past generation); the mapping is the classical LD-Ne approximation, used for this diagnostic only. **Compare:** not compared (no reference result); same method as the BLAG GONE2 robustness notebooks.

## gone2-block-size
**What:** a GONE2 bootstrap block spans 21 cM by default (at species.recombination_rate) instead of twice the largest recombination distance GONE2 uses (2 × 5.27 cM, for its upper bound c = 0.05), and a configured block under 20 cM is refused instead of drawing a warning. **Why:** every block becomes one chromosome of the replicate and GONE2 stops on any chromosome spanning less than 20 cM; 21 cM is that minimum plus a margin, and it is still longer than twice the largest distance. **Compare:** no reference result; the BLAG GONE1 bootstrap drew whole chromosomes.

## stairway-projection
**What:** Moira builds the Stairway Plot 2 site frequency spectrum itself, projecting every site (hypergeometric) to n chromosomes per group, n being by default the largest size keeping at least 90% of the group's polymorphic sites; L is the group's callable length. **Why:** the reference method binned sites with missing genotypes by their raw allele count, so a site with fewer called chromosomes landed in a bin of the full sample size and biased the spectrum towards rare variants. **Compare:** no reference result (the HUGO notebooks only plotted Stairway summaries); shape and order of magnitude of Ne(t).

## h12-site-filter
**What:** H12 windows are built on the group callable mask (and region set), from sites with no missing haplotype in the group and a within-group minor allele frequency of at least 0.01; a chromosome with fewer kept sites than one window gives no window. The reference method used no mask, kept sites with missing haplotypes, relied on its input for the frequency filter and returned one window of all sites below one window's worth. **Why:** missing haplotypes distort haplotype counts, the callable mask applies to every analysis, and a shorter window is not comparable with the others. **Compare:** numerically (class A) only with `params.h12.use_mask: false` on the same input sites; otherwise the H12 profiles along the genome qualitatively.

## xpehh-standardization
**What:** XP-EHH is standardised once per pair over every analysed chromosome (mean 0, standard deviation 1 over the genome) instead of per chromosome; the raw score is kept beside it. **Why:** scores standardised per chromosome are not comparable between chromosomes, and outliers are pooled over the genome. **Compare:** numerically (class A) on the raw score (`xpehh_raw`), standardised per chromosome as the reference method did; the standardised scores qualitatively.

## windowed-fst-hudson
**What:** windowed Fst is Hudson's (the ratio of the summed numerators and denominators of the window) instead of Weir and Cockerham's; Dxy is the summed per-site divergence over the callable bases of the window span, the sites under the frequency filter adding no divergence (as in the reference method). **Why:** Hudson's estimator is the one used for genome-wide Fst and does not depend on sample sizes. **Compare:** windows match one to one; Fst qualitatively (same peaks), Dxy numerically.
