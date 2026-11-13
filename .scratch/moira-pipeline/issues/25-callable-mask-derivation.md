# Callable-site mask derived from an all-sites VCF

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: none
Assignee: loic (claimed by Claude session)

## Question

Since the upstream VCFs contain all sites, decide how Moira derives the callable (accessible) mask: per-site criteria (minimum depth, minimum fraction of called genotypes, maximum depth, optional mappability or repeat BED to intersect), whether the mask is computed per group or for all samples, output format (BED and compressed per-chromosome bitmask), and which analyses consume it: pi and theta denominators, ROH, LD decay, GONE2 SNP selection, Fst/Dxy windows. Also decide how an externally supplied mask combines with the derived one, and the fallback when only a variants-only VCF is given.

## Comments

Resolution (grilling with the user, 2026-11-13; all five proposals accepted). All values editable in config.
- Per-site criteria on the all-sites VCF, computed after sample exclusion: fraction of called genotypes >= `min_called_fraction` (default 0.9); site mean depth within a range expressed as multiples of the genome-wide median depth (`min_depth_factor` 0.5, `max_depth_factor` 2.0); FILTER PASS or ".". Defaults to be recalibrated on the upstream IFB pipeline data at the first run.
- Scope: one mask per group (criteria applied within the group) for intra-group statistics (pi, theta, Tajima D, ROH, LD decay, GONE2, H12), and one global mask (criteria applied across all retained samples) for between-group comparisons (Fst, Dxy, XP-EHH, BayPass) and global analyses (PCA, ADMIXTURE, LocalPCA).
- Format and computation: one tabix-indexed compressed BED (`.bed.gz` + index) per chromosome and per mask, computed in streaming per chromosome in parallel with bcftools, never loading the whole VCF. Consumed two ways: `bcftools -T` to filter a VCF, and an `is_accessible` boolean array rebuilt on demand by scikit-allel2 from the BED and the chromosome length in the .fai.
- Use: the mask is applied to every analysis by default (the derived biallelic PASS stage is already filtered), with a per-analysis `use_mask: false` option to reproduce the legacy behaviour of LocalPCA and LD decay; differences from legacy results are recorded in docs/divergences.md.
- External mask and fallback: an optional external BED (mappability, repeats: `masks.external`) is intersected (AND) with the derived mask; with a variants-only VCF (`vcf.sites: variants`) the external mask is required to get callable lengths, otherwise the chromosome-length warning applies.
