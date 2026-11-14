# 13: Fst (Hudson, block standard error)

**What to build:** A researcher gets Fst with block standard errors and z-scores for every contrast.

**Blocked by:** 04 Data stages and filter profiles; 05 Figure foundations

**Status:** done

- [x] Hudson estimator with block jackknife standard error (default block 10,000 variants)
- [x] Uses biallelic sites segregating in both groups of the contrast
- [x] Groups below the minimum size are skipped with a message
- [x] Outputs an Fst table, standard-error table, z-score table and a heatmap
- [x] Placeholder or constant standard errors cannot occur: z-scores vary with the data
