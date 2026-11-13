# Canonical methods for Structure

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: 01, 05
Assignee: loic (claimed by Claude session)

## Question

Using the structure inventory, pick the canonical method and parameters for PCA, LocalPCA/inversion karyotyping and ADMIXTURE, the input data stage and filters each uses, and which outputs/figures are required.

## Comments

Resolution (grilling with the user, 2026-11-13; research in research/01-structure.md):
- All method parameters below are editable in the Snakemake config file; the values listed are defaults.
- PCA: canonical = the November 2026 scikit-allel2 version (PASS, missing <= 5%, MAF >= 0.05, LD 500/200/r2 0.1, 10 components, patterson scaler, no subsampling), as a named profile `pca`. Chromosomes/regions are a config option: autosomes by default; the Anopheles dataset config uses 3L and 3R (inversion-free), which is the normal case. The legacy PCA restricted to inversion regions was a special case.
- Inversion karyotyping (optional module): PCA inside each declared inversion region, then automatic classification of PC1 into 3 groups (homozygous standard, heterozygous, homozygous inverted) by k-means k=3; output is a per-sample karyotype table usable as stratification by other rules. Manual MDS thresholds are dropped.
- LocalPCA (lostruct): window type snp, default 1000 SNPs (config parameter), on the MAF >= 1% BCF, k=2, MDS=10, one chromosome at a time. Required outputs: MDS coordinates CSV, MDS along the genome, MDS scatter, automatically detected corner regions. Manual-threshold window extraction stays outside the pipeline.
- ADMIXTURE: legacy design kept (region cut, MAF >= 1%, LD 500/500/0.1, 10 random 100k-SNP subsets, K=1..5, 10 replicates, --cv) with a global seed in config from which subsets and per-(subset, K, replicate) seeds derive deterministically; K range, number of subsets and replicates are config parameters. pong is an optional module, not a required output; required outputs are the cross-validation error table and per-K plots.
- Required outputs (one figure per file, no composites; colour by the metadata grouping column, optional columns such as sex or year allowed): PCA scree, PC1-PC2 and PC3-PC4 by group, coordinates and loadings CSV; inversions: PC1-PC2 in region, PC1 histogram with the 3 classes, karyotype table; LocalPCA: MDS along genome, MDS scatter, MDS CSV; ADMIXTURE: CV error per K (violin), Q bar plots per K (best replicate).
