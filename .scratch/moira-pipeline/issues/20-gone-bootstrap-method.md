# GONE2 bootstrapping on 100 replicates

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: none (19 closed)
Assignee: loic (claimed by Claude session)

## Question

Decide the bootstrap/replicate design for GONE2 uncertainty (about 100 replicates rather than 30 runs): what is resampled, how seeds derive from the global seed, how intervals are computed, runtime budget on 28 cores, and how it replaces or complements the 30-run t-interval in the demography decision.

## Comments

Resolution (grilling with the user, 2026-11-13; research in research/19-gone-bootstrap.md; all three proposals accepted):
- Unit: contiguous genomic blocks of fixed physical size (`bootstrap.block_size_mb`), treated as pseudo-chromosomes: the same number of blocks is drawn with replacement and renumbered as distinct chromosomes (GONE2 only counts SNP pairs within a chromosome). Default block size computed in config as twice GONE2's maximum recombination distance (-u, default 0.05 = 5 cM) given `species.recombination_rate` (about 2.1 Mb per 5 cM at 2.4 cM/Mb, so about 4.2 Mb default). Guards: warning if the block is shorter than that distance (it would drop long-distance pairs and bias recent Ne); bootstrap disabled with fallback to independent runs if fewer than 20 blocks (configurable).
- Design: 100 bootstrap replicates (config), one seeded GONE2 run each, plus a full-data point estimate from independent runs (10, config; median). Resampling and `-S` seeds derive from the global seed, the group and the replicate number; each group has its own generator (the BLAG_Conklin script shared one generator, making draws depend on group order).
- Interval: 2.5 and 97.5 percentiles of Ne per generation over the 100 bootstrap curves, with the full-data point estimate as the central curve. `gone2.uncertainty` accepts `bootstrap` (default) or `runs` (mean and t-interval over independent runs, the cheap fallback decided in the demography ticket).
- Open for the execution-strategy fog: total runtime on 28 cores (threads per run versus parallel runs), to be measured on one group.
