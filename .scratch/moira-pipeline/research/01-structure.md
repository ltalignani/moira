# 01 - Legacy Structure analyses inventory

Scope: `/Users/loic/research/project/Ag1000gCM_PopGen/SNP_analyses/1_Analyses/{2_LocalPCA,3_PCA,4_ADMIXTURE}`.
Read-only. renv/ and .Rproj.user/ ignored. Notebooks read as code cells only (outputs skipped, except that
log files and result CSVs were checked to confirm which run produced what). Dates are taken from file names
where present, otherwise from file mtime (marked "mtime"). Nothing was executed. No design decisions.

Path shorthand used below: `SNP` = `.../SNP_analyses`, `A1` = `SNP/1_Analyses`, `D0` = `SNP/0_Data`.

## 0. Cross-analysis snapshot

| Analysis | Newest script (by name/mtime) | Input stage | Main params | Newest complete output |
|---|---|---|---|---|
| 2_LocalPCA (lostruct) | `2_LocalPCA/1_Scripts/run1/run_lostruct.R` (mtime 2025-07-24), launched via `Script_lostruct.sh` (mtime 2025-09-05) | per-chrom BCF from `D0/bcf/` or `D0/bcf/maf/` (`*.maf01.bcf`) | window = 1000 SNP or 10000 SNP; k=2 PCs; MDS=10 | run `..._jobid_033132` (10k, 2025-09-05, exit 0); run `..._jobid_198292` (1k maf, 2025-09-03, feeds `2_Results/`) |
| 3_PCA | `3_PCA/1_Scripts/20261103_PCA_chrom3_biallelic_allel2.ipynb` (2026-11-03/05) | biallelic VCF (`D0/vcf/biallelic/CMgam/`) -> zarr (v2 in 2025, v3 in 2026) | 2026: FILTER_PASS, missing<=5%, MAF>=0.05, LD size 500 step 200 r2<0.1, 10 PCs | 2025 notebook has the most outputs (chrom3 + 2La + 2Rb); 2026 notebook output files exist in `2_Results/` but under different names |
| 4_ADMIXTURE | `4_ADMIXTURE/1_Scripts/20250829_CVE_Admixture.ipynb` (mtime 2025-11-24) | chrom 3L+3R VCF, region-cut, MAF 1%, LD-pruned, 100k-SNP random subsets (plink bed) | K=1..5, 10 random subsets (F1-F10), 10 replicate runs (r1-r10), `--cv` | `2_Results/cve/Ag1000gCM_PopGen.CV.txt` (500 lines = 5 K x 10 F x 10 r) and `2_Results/output/r10/` (500 .P, 500 .Q) |

Mixed signals: the 2025 notebooks in 3_PCA and 4_ADMIXTURE and LocalPCA all hard-code `/Users/loic/...` or
`/Users/loictalignani/...` absolute paths (see section 5).

---

## 1. 2_LocalPCA (lostruct)

### 1.1 Files (run1 is the only run folder)

`2_LocalPCA/1_Scripts/run1/` (name/mtime):

| File | Date | Role | Status |
|---|---|---|---|
| `run_lostruct.R` | mtime 2025-07-24 | Main R driver: windows BCF per chrom, `eigen_windows` (k PCs), `pc_dist`, `cmdscale` (MDS) | Current driver. Only R script that computes results |
| `setup_env.R` | mtime 2025-07-28 | One-time renv init + `install.packages` + `renv::snapshot()` | Setup helper |
| `Script_lostruct.sh` | mtime 2025-09-05 | Local bash launcher (French comments); hard-codes `-s 10000`, JOB_NAME `10Ksnp_run1_lostruct_local`, DATA_DIR `D0/bcf/maf` | Matches run 033132 |
| `Script_lostruct_slurm.sh` | mtime 2025-07-28 | SLURM (acct `invalbo`, partition `fast`, 16 cpu, 16G, 2h59m); `-s 1000`; input `/shared/projects/invalbo/.../0_Data/bcf` (no maf dir) | Matches run 835369 |
| `Script_Summarize_run.sh` | mtime 2025-09-08 | `templater::render_template("summarize_run.Rmd", output=".../type_snp_size_10000_weights_none_jobid_033132/run_summary.html")` | Matches run 033132 |
| `summarize_run.Rmd` | mtime 2025-09-02 | HTML report: MDS scatter, chrom-along-genome plots, "corner" detection, PCA of corner regions | Current report template |
| `config.json` (at run1 root) | mtime 2025-07-28 | Copy of run 835369 config, not read by any code (run_lostruct.R writes config into each outdir) | Stray artifact |
| `README.md` | mtime 2025-07-28 | Protocol (setup_env, renv restore, run command) | Stale (see 1.7) |
| `20250716_PCA_inversions.ipynb` | name 2025-07-16; mtime 2025-11-13 | Pulls PC1/PC2 for windows selected by MDS thresholds, scatter plots for 2La / 2Rb / 2R / 2L regions; reads run 835369 | Output plots in `2_Results/figures/` |
| `mds_coords_selection.ipynb` | undated; mtime 2025-11-20 | Threshold selection on MDS1-4 per chrom; writes selected windows and matched PCA rows CSVs into `.../835369/MDS/` | Reads run 835369 |
| `LocalPCA_artwork.ipynb` | undated; mtime 2025-11-24 | Final figures: MDS along genome with thresholds, scatter, outlier summaries; reads run 198292 | Most recent notebook in folder |
| `logs/1Ksnp_run1_10nmds_lostruct_001.Rout` | 2025-07-28 | 8 MB R log for run 835369 (path in README) | Log |
| `1Ksnp_run1_lostruct_local_20250903_184449_66961.{out,err}` | 2025-09-03 | Launcher log for run 198292 (`Running Local PCA for 1k snps windows`, exit 0) | Log; launcher is NOT in folder |
| `10Ksnp_run1_lostruct_local_20250905_131845_14020.{out,err}`, `10Ksnp_run1_10nmds_lostruct_20250905_131845_14020.Rout` | 2025-09-05 | Launcher + R log for run 033132 (exit 0) | Log |
| `.RData`, `.Rhistory`, `.Rprofile`, `run1.Rproj`, `.Rproj.user/` | various | RStudio session state | Not pipeline inputs |

`2_LocalPCA/` root: `README.md` (945 bytes, dated 2025-07-16; describes a different layout with `figure/`, `Script_CompTemp.sh`, `summarize_run_base.Rmd`), `2_Results/`.

### 1.2 Runs (`lostruct_results/`)

| Run dir (jobid) | Start (config.json) | Input BCF dir | size | npc | nmds | missing | subsample | Per-chrom windows (2L/2R/3L/3R/X) | Notes |
|---|---|---|---|---|---|---|---|---|---|
| `type_snp_size_1000_weights_none_jobid_835369` | 2025-07-24 09:09 | `D0/bcf/` (non-maf names `...CMgam.2L.bcf`) | 1000 | 2 | 10 | 0 | 1 | 8906 / 12047 / 7897 / 10752 / 4472 | Only run with `MDS/` subfolder (37 threshold CSVs), `corner.covmat_{1,2,3}.csv`, `mds.corners.csv`. Used by 20250716 and mds_coords_selection notebooks |
| `type_snp_size_1000_weights_none_jobid_198292` | 2025-09-03 18:44 | `D0/bcf/maf/` (`*.maf01.bcf`) | 1000 | 2 | 10 | 0 | 1 | 1663 / 2352 / 1338 / 1917 / 623 (= `2_Results/LocalPCA_results.csv`, 7893 rows) | Has per-chrom `.pca.csv` and `.regions.csv`, `mds_coords.csv`, `run_summary.html/.md`. Used by LocalPCA_artwork |
| `type_snp_size_10000_weights_none_jobid_033132` | 2025-09-05 13:18 | `D0/bcf/maf/` | 10000 | 2 | 10 | 0 | 1 | 166 / 235 / 133 / 191 / 62 | Matches Script_lostruct.sh and Script_Summarize_run.sh. Exit 0 in log |

All runs: `type snp`, `weights none` (weights=1), no `-k` given (default k=2 from run_lostruct.R), `-M 0` (missing), `-S 1` (subsample).
Per-chrom outputs: `<chrom>.pca.csv` (eigen rows per window), `<chrom>.regions.csv` (chrom/start/end per window), `mds_coords.csv`
(columns chrom, window, MDS1..MDS10), `config.json`, `figure/run_summary/`, `cache/`.

### 1.3 Tools and libraries

- R: lostruct (`petrelharp/local_pca/lostruct`, GitHub), templater (`petrelharp/templater`), optparse, data.table, jsonlite, colorspace, RColorBrewer, devtools, Rcpp, RSpectra, BiocManager (setup_env.R). renv used for restore.
- R version: renv path in the 033132 `Rout` says `R-4.5/aarch64-apple-darwin20` (local); SLURM script loads `r/4.3.1`. (contradiction, see 1.7)
- bcftools 1.15.1 is `module load`ed in SLURM script, and checked (optional) in Script_lostruct.sh; no R or shell step in the folder calls bcftools directly (lostruct reads BCF itself).
- Python notebooks: pandas, matplotlib, seaborn, adjustText. Kernel `python3`.
- SLURM: `#SBATCH -A invalbo`, `--mail-user=loic.talignani@ird.fr` (personal address in a file, not to be copied).

### 1.4 Inputs

- BCF per chromosome, biallelic CMgam: `ag1000g.phase2.ar1.pass.biallelic.CMgam.{2L,2R,3L,3R,X}.bcf`.
  - Unfiltered-name set in `D0/bcf/` (used by 835369 and SLURM script).
  - `maf01` set in `D0/bcf/maf/` (used by 198292, 033132 and Script_lostruct.sh DATA_DIR).
  - The `maf01` suffix implies a 1% MAF filter, but no MAF filtering code exists in this folder; upstream filter not verified.
- `sample_info.tsv` (run1/): columns `ID`, `population` (run_lostruct.R expects this; Rmd lowercases names). Not inspected in full.
- Notebooks read run outputs: `mds_coords.csv`, `<chrom>.pca.csv`, `<chrom>.regions.csv`, `LocalPCA_results.csv`.

### 1.5 Filters and parameters (what the code actually does)

- Window type `snp` (`-t snp`), size 1000 or 10000 (`-s`), windows built by `vcf_windower`. lostruct trims chromosome ends (logged, e.g. `2L: 85 SNPs`).
- PCA per window: k = 2 (`-k` default), weights = 1.
- Distance: `pc_dist(npc=2)`. MDS: `cmdscale(k = nmds = 10)` (`-m 10`).
- No LD pruning, no MAF filter, no missing-data filter in run_lostruct.R (missing=0 default; `-M` injects NA only if >0).
- Optional: `-M` (missing rate, injects `rbinom`), `-S` (subsample individuals per population with `sample()`), `-w` (weight file). None used in recorded runs.
- Chromosome list is taken from file names in `-i` dir (`bcf.files <- list.files(..., ".*.(bcf|vcf.gz|vcf.bgz)$")`), so the 5 chroms come from directory content.
- Report (`summarize_run.Rmd`): corners via `corners(mds, prop = .09)`, `corner.npc <- 4`, chromosome lengths hard-coded (2R 61545105, 2L 49364325, 3R 53200684, ...).
- Notebook thresholds (for reference, these are hand-chosen):
  - mds_coords_selection (run 835369): MDS1 > 0.8 (2L); MDS1 > 0.2 (2R); MDS2 < -0.6 (2R); MDS3 > 0.1 (2R, "1st region"); MDS3 < -0.1 (2R, "2nd region"); MDS3 < -0.3 (2L); MDS4 < -0.1 (2R).
  - 20250716_PCA_inversions: labels reference thresh 0.8, -0.6, 0.1, -0.1, -0.3, -0.7 and "2La", "2Rb" (labels only; cut not in code, the cuts are the same MDS selection CSVs).
  - LocalPCA_artwork (run 198292): plot calls with MDS1 > 0.1, MDS2 < -0.05 (cell 10/11), and in cell 19 MDS1>0.1, MDS2>0.1 and <-0.05, MDS3>0.05, MDS4>0.1.

### 1.6 Randomness and seeds

- run_lostruct.R: no `set.seed` call anywhere. RNG use only when optional features are active: `runif` for default jobid (when `-j` not given; the jobid is then random and names the output dir), `sample()` when `-S < 1`, `rbinom()` when `-M > 0`. None of the three recorded runs used `-S` or `-M`, so their randomness is only the jobid.
- summarize_run.Rmd, the notebooks: no seed.
- Note: the run dirs' jobid values (835369, 198292, 033132) show the jobid is random per run, not fixed.

### 1.7 Contradictions and dead code (LocalPCA)

1. README vs. folder: README (`2_LocalPCA/README.md` and `run1` README) names `summarize_run_base.Rmd`, `Script_CompTemp.sh`, `figure/` at top level, and `logs/..._001.Rout`. Only `summarize_run.Rmd`, `Script_Summarize_run.sh`, `logs/1Ksnp_run1_10nmds_lostruct_001.Rout` exist. README step says "in summarize_run_base.Rmd update the paths" - no such file.
2. R version: Rout shows R-4.5 renv library, SLURM loads `r/4.3.1`.
3. `Script_lostruct.sh` hard-codes size 10000 and JOB_NAME `10Ksnp...`; yet the 1k run 198292 log is named `1Ksnp_run1_lostruct_local_...` and its header says `Running Local PCA for 1k snps windows`. So the 1k run was launched by a version of the launcher that is not in the folder.
4. `Script_lostruct.sh` DATA_DIR fallback to `./data` if the maf dir is missing (silent switch of input source; only prints a warning).
5. OMP threads: `Script_lostruct.sh` uses 4 threads; SLURM requests 16 cpus. No threading flag reaches R.
6. `summarize_run.Rmd`:
   - Setup chunk reads `opt$chrom_names` from config.json. No config.json in any run has `chrom_names` (they have `bcf_file_names`), so it is NULL; the plotting chunk then overwrites `chroms <- c("2R","2L","3R","3L","X")`. The first assignment is effectively dead.
   - `find_config_file()` returns the first config.json found in `lostruct_results/*/` (list.dirs order, not sorted). With three runs present, the report input is not fixed by the code.
   - Doc header example path `type_snp_size_10000_jobid_324902` does not exist.
   - Rmd is written in French comments and English code; mixed.
7. `mds_coords_selection.ipynb`: windows in `mds_coords.csv` are 1-based (`seq_len`, first window = 1), but the selection applies them with `df2.iloc[window_values]` (0-based positional). Possible off-by-one; not checked against data.
8. `LocalPCA_artwork.ipynb`: function definitions appear several times (cells 4-8, 14-15, then a full 652-line redefinition in cell 18). Cell 19 relies on cell 18 definitions (`mds3_pos`, `mds4_pos`). Cell 9 `csv_path` and the commented `csv_path` lines point to run 198292; regions file names are hard-coded `...CMgam.{chrom}.maf01.regions.csv`.
9. `20250716_PCA_inversions.ipynb` is dated 2025-07-16 but reads run 835369, whose start is 2025-07-24 (filename date predates the run it uses).
10. `config.json` at run1 root: copy of 835369 config, not used by any code.
11. `run_lostruct.R` starts with `source("renv/activate.R")`, so it needs renv/ in the working directory; the launchers `cd` into run1 before calling it.

---

## 2. 3_PCA

### 2.1 Files

`3_PCA/1_Scripts/` (name date / mtime):

| File | Date | Role | Notes |
|---|---|---|---|
| `220250717_Generate_biallelic_data_for_PCA.ipynb` | name 2025-07-17 (note leading "2" typo); mtime 2025-11-24 | bcftools index+concat (3L+3R) -> `CMgam_chrom3_biallelic.zarr` (v2) via `allel.vcf_to_zarr`; allele counts per population (`Gen_species`) -> `biallelic_allele_counts_CMgam_chrom3.zarr` | Preprocessing for 2025 PCA. Imports `allel` (scikit-allel) |
| `common.ipynb` | undated; mtime 2025-11-20 | Loaded with `%run` from the 2025 PCA notebook. Sets `np.random.seed(42)`, `random.seed(42)`; reads `samples.meta.for.diversity.csv`; defines colour palettes and population labels | Shared setup for 2025 notebooks |
| `20250717_PCA_chrom3_biallelic.ipynb` | name 2025-07-17; mtime 2025-11-20 | Main 2025 PCA. 148 cells. chrom3 PCA, then inversion 2La and 2Rb PCAs with their own VCF->zarr conversion | Most complete 2025 analysis |
| `20261103_VCF_to_zarr_v3_allel2.ipynb` | name 2026-11-03; mtime 2026-11-03 | VCF -> zarr v3 (allel2) for each available chrom of biallelic CMgam VCF; skips existing stores (overwrite=False) | Newest preprocessing |
| `20261103_PCA_chrom3_biallelic_allel2.ipynb` | name 2026-11-03; mtime 2026-11-05 | Newest PCA (chrom 3L + 3R), reads zarr v3, filters, LD prune, PCA, figures, coordinates CSV | Newest analysis |

`3_PCA/README.md`: 0 bytes. `3_PCA/2_Results/`: outputs of both years (see 2.5).

### 2.2 Tools and libraries

- 2025 notebooks: `allel` (cell 2 of 2025 PCA imports `allel2` as the name `allel2`; later cells use `allel`), `zarr` (v2), `numcodecs`, `pandas`, `numpy`, `scipy`, `h5py`, `matplotlib`, `seaborn`, `ipytree`, `plotly` not used here. bcftools (shell cells). `Gen_species` groupby uses `count_alleles_subpops`.
- 2026 notebooks: `allel2` (`import allel2 as allel`), `zarr` v3 (`zarr_format=3`), numpy, pandas, matplotlib. Kernel `venv_allel2` (Python 3.14, per markdown cell).
- Both years: PCA via `allel.pca(..., n_components=10, scaler='patterson')`. 2026 adds `ploidy=2`.

### 2.3 Inputs

- 2025: `D0/vcf/biallelic/CMgam/ag1000g.phase2.ar1.pass.biallelic.CMgam.acc.{3L,3R}.vcf.gz`, then concatenated to `...acc.chrom3.vcf.gz`; `D0/vcf/biallelic/inversions/ag1000g.phase2.ar1.pass.biallelic.CMgam.inv.{2L,2R}.vcf.gz` for 2La and 2Rb.
- 2026: `D0/vcf/biallelic/CMgam/ag1000g.phase2.ar1.pass.biallelic.CMgam.{2L,2R,3L,3R,X}.vcf.gz` (converted only if present), zarr out to `D0/zarr_v3/biallelic/CMgam/`.
- Sample metadata: see 2.6 (three different files across the three analysis folders).

### 2.4 Filters, parameters and LD

2025 (`20250717_PCA_chrom3_biallelic.ipynb`):
- Variant filter: `max_allele() == 1` (biallelic) and `ac[:, :2].min(axis=1) > 1` (minor allele count >= 2: drops singletons and monomorphic sites; doubletons kept). No MAF threshold, no missing filter in this notebook; FILTER_PASS not applied at this step (the VCF is "pass" by name only).
- LD pruning: `ld_prune(gn, size=50, step=5, threshold=.8, n_iter=10)` (function defined in cell 31; r2 < 0.8 threshold; repeated 10 iterations).
- Random subsample: `n = 100000`, `np.random.choice(gnu.shape[0], n, replace=False)`, sorted. Done three times: chrom3, 2La, 2Rb.
- PCA: `allel.pca(gnr, n_components=10, scaler='patterson')`.
- Figures: 900 dpi jpg/pdf; components CSV (loadings) and sample PC columns added to `df_samples`.

2025 preprocessing (`220250717_...`): no filters beyond the VCF; biallelic already; per-population allele counts for `CMgam` only.

2026 VCF->zarr (`20261103_VCF_to_zarr_v3_allel2.ipynb`): FIELDS CHROM, POS, REF, ALT, QUAL, FILTER_PASS, GT; `chunk_length=10000`, `chunk_width=64`, `zarr_format=3`.

2026 PCA (`20261103_PCA_chrom3_biallelic_allel2.ipynb`), constants:
- `CHROMS = ['3L','3R']`, `MAF_MIN = 0.05`, `MISSING_MAX = 0.05`, `N_PCA = 10`, `LD_SIZE = 500`, `LD_STEP = 200`, `LD_THRESH = 0.1`.
- Filters in order: FILTER_PASS; missing rate <= 0.05 per variant; MAF >= 0.05 (`maf = min(p, 1-p)`); `to_n_alt`; `locate_unlinked(size=500, step=200, threshold=0.1)` per chrom; then concat 3L+3R and PCA.
- No random subsampling. No seed.

Generate notebook (2025): `np.random.choice(n, n, replace=False)` then sort, for 3L and 3R. With n = all variants this is a full permutation sorted back to identity; the resulting `positions3l/3r` lists are not used afterwards. Effectively a no-op.

### 2.5 Outputs

2025 notebooks (write to `3_PCA/2_Results/`):
- `PCA_CMgam_chrom3.jpg`, `PCA_CMgam_chrom3_filtered.{jpg,pdf}`, `PCA_CMgam_chrom3_filtered_PC1&PC2.{jpg,pdf}`, `PCA_CMgam_filtered_components.csv`
- Inversion 2La: `PCA_CMgam_inversion_2La.jpg`, `..._PC1&PC2.jpg`, `..._separate.jpg/pdf`, `..._components.csv`, `Density_PC1_...` and `Histogram_PC1_...` (not in code; likely older/removed cells)
- Inversion 2Rb: analogous set.
- Note: code writes `PCA_CMgam_inv_2La.pdf` and `PCA_CMgam_inv_2Rb.pdf`; results have `PCA_CMgam_inv_2Rb.pdf` but `PCA_CMgam_inversion_2La.pdf`.

2026 PCA (`20261103_PCA_chrom3_biallelic_allel2.ipynb`) writes to `3_PCA/2_Results/`:
- Code names: `PCA_chrom3_CMgam_screeplot_allel2.png`, `PCA_chrom3_CMgam_allel2.{png,pdf}`, `PCA_chrom3_CMgam_coords_allel2.csv`.
- Files actually present (Nov 3 2026): `PCA_chrom3_CMgam_biallelic_screeplot_allel2.png`, `PCA_chrom3_CMgam_biallelic_allel2.{pdf,png}`, `PCA_chrom3_CMgam_biallelic_coords_allel2.csv`. The names include `_biallelic_`, which the notebook in the folder does not produce.

### 2.6 Sample metadata (three different files)

| Used by | File (under `SNP/Metadata/`) | Columns used |
|---|---|---|
| 2025 PCA, common.ipynb, Generate notebook | `samples.meta.for.diversity.csv` | `INDV`, `Sites`, `Gen_species` |
| ADMIXTURE common.ipynb | `samples.all.div.csv` | `ox_code`, `location`, `population` |
| 2026 PCA | `samples.meta.txt` (tab-sep) | `ox_code`, `location`, `population` |

### 2.7 Most recent / most complete

- Most recent: `20261103_VCF_to_zarr_v3_allel2.ipynb` + `20261103_PCA_chrom3_biallelic_allel2.ipynb` (both 2026-11). Their CSV/PNG outputs in `2_Results/` are dated Nov 3 2026 but use different names from the notebook.
- Most complete: `20250717_PCA_chrom3_biallelic.ipynb` (chrom3 + inversions 2La, 2Rb, several figure variants, loadings).

### 2.8 Contradictions and dead code (3_PCA)

1. Hard-coded paths: `20250717_PCA_chrom3_biallelic.ipynb` cell 1 does `os.chdir("/Users/loictalignani/...")`; `common.ipynb` and the Generate notebook use `/Users/loictalignani/` or `/Users/loic/` mixed; 2026 notebooks use `/Users/loic/...`. The `loictalignani` path differs from `loic`.
2. Generate notebook VCF comment says "MAF filtered and LD-pruned, made during the admixture analysis", but the file opened is the plain `...acc.3R.vcf.gz`. Comment is wrong or file is wrong.
3. `allel` vs `allel2` mixed in 2025 notebooks (e.g. cell 2 imports allel2, cell 26 uses `allel.GenotypeChunkedArray`/`allel.pca` later).
4. Group key mismatch: Generate notebook groups by `Gen_species`; `common.ipynb` and 2025 PCA use `Sites`. Population labels also differ (2025 PCA merges "Gado Badzere / Zembe Borongo"; `common.ipynb` lists them separately).
5. Figure saves duplicated: cells 60 and 61 both write `PCA_CMgam_chrom3_filtered.*`; cells 108 and 147 write `PCA_CMgam_inv_2La.pdf` / `_inv_2Rb.pdf` names not present in results.
6. 2026 output names differ from the notebook (see 2.5).
7. 2026 PCA cell 13 uses both `out_png` and an explicit save path; cell 14 saves the screeplot to a third name.
8. `3_PCA/README.md` is empty (0 bytes).
9. Mixed language: 2026 notebooks use French labels and some English code comments.
10. `20250717_PCA_chrom3_biallelic.ipynb` cell 31 defines `ld_prune`; later LD cells reuse it.
11. Seed: 2025 PCA relies on `%run common.ipynb` (seed 42) for its `np.random.choice`; the Generate notebook does not `%run` common, so its `choice` calls are unseeded (but no-op, see 2.4). 2026 has no randomness.

---

## 3. 4_ADMIXTURE

### 3.1 Files

`4_ADMIXTURE/1_Scripts/` (name / mtime):

| File | Date | Role | Notes |
|---|---|---|---|
| `20250721_Admixture.ipynb` | name 2025-07-21; mtime 2025-08-29 | Bash-cell notebook: region cut, MAF, LD pruning, 10 random 100k-SNP subsets, plink bed, admixture loops (commented), CV compile, pong (commented/active) | Pipeline notebook |
| `admixture.sh` | mtime 2025-07-21 | SLURM array 1-10 (= F index); `$1` = K; 10 replicates `-s ${RANDOM} -j8 --cv`; copies `.Q`/`.P`/`.out` to `2_Results/` | Identical to embedded cell 44 of 20250721 notebook except a trailing newline |
| `20250829_CVE_Admixture.ipynb` | name 2025-08-29; mtime 2025-11-24 | Reads CV.txt, computes means per K, abs diffs, plotly figures (CVE scatter, violin), writes PNG/PDF/HTML and CSV | Most recent analysis notebook |
| `common.ipynb` | undated; mtime 2025-11-20 | `np.random.seed(42)`, `random.seed(42)`, metadata `samples.all.div.csv`, 12 population labels, colour palettes, `plot_pca_coords`/`fig_pca` helpers | Loaded by CVE notebook via `%run` |

`4_ADMIXTURE/README.md`: 0 bytes.

### 3.2 Tools

- bcftools (`filter --regions`, `view -q 0.01:minor`, `concat`, `index`), vcftools (`--plink`, `--recode --positions`), plink (version not stated; flags `--make-bed`, `--indep-pairwise`, `--allow-extra-chr`, `--keep-allele-order`), shuf, awk, sed, gzip.
- admixture 1.3.0 (`module load admixture/1.3.0` in SLURM).
- pong (external; used in 20250721 notebook cells 57-58; output pong_output_* dirs and mainviz_* files in `2_Results/output/`).
- Python: pandas, plotly (+ kaleido for `write_image`), numpy, seaborn, matplotlib, ipytree, numcodecs, zarr, h5py (common.ipynb imports; ADMIXTURE itself not run in python).

### 3.3 Inputs

- `D0/vcf/biallelic/CMgam/ag1000g.phase2.ar1.pass.biallelic.CMgam.acc.{3L,3R}.vcf.gz` (chrom 3 only).
- Region cut (20250721 cell 5): `3L:15000000-41000000`, `3R:1-37000000` (bcftools filter --regions).
- Output of pipeline: plink bed set `D0/vcf/biallelic/plinkfiles/dwnsmpl.filt/ag1000g.phase2.ar1.pass.biallelic.CMgam.acc.region.maf01.chrom3.LDpruned.plink.F{1..10}.{bed,bim,fam}` (not in this folder).

### 3.4 Filters, parameters, sampling

Pipeline order, with exact parameters from the notebook:
1. Index VCFs (bcftools index).
2. Region cut: `bcftools filter --regions` (3L 15-41 Mb; 3R 1-37 Mb).
3. MAF: `bcftools view -q 0.01:minor` (MAF >= 1%). Output name `...region.maf01.{chrom}.vcf.gz`.
4. LD pruning per chrom: `vcftools --plink`; rename chrom to 1 for plink; `plink --indep-pairwise 500 500 0.1` (window 500 SNPs, step 500, r2 threshold 0.1); `vcftools --positions prune.in --recode`. Chrom name reset to 3L/3R.
5. Concatenate 3L + 3R -> `...maf01.chrom3.LDpruned.vcf.gz`; copy header; for K in 1..10: `shuf -n 100000` of all LD-pruned SNP lines -> `...K{1..10}.vcf.gz` (10 random subsets, unseeded `shuf`).
6. `plink --vcf ... --keep-allele-order --make-bed` -> `plinkfiles/dwnsmpl.filt/...plink.F{K}`. Then awk sets column 1 (chrom) to 0 in `.bim`.
7. Admixture: `admixture -s ${RANDOM} -j8 --cv <bed> $K` (seed from bash RANDOM, so different every run), 10 replicates (r1..r10) per F (1..10) per K (1..5). Outputs `.P`, `.Q`, `.out` (log).
8. CV compile: `awk '$1=="CV"{print K,$4}'` over logs (K=1..5, F=1..10, r=1..10) -> `2_Results/cve/Ag1000gCM_PopGen.CV.txt`.
9. pong: Qfilemap generated for F 1..10, K 1..5, r 1..10 -> `CMgam.multiplerun.r10.Qfilemap`; `pong -m ... -n pong_pop_order_expandednames.txt --color_list ... --greedy -s .95 -i converted_data.ind2pop -v`.

Parameter summary: K range 1-5 (admixture.sh comment uses `for K in {1..5}`); 10 random SNP subsets (F1-F10) of 100,000 SNPs; 10 replicate runs per (F,K) with `--cv` (CV fold count not set in code, so admixture's own default applies); MAF 1%; LD r2 0.1 window 500.

### 3.5 Randomness and seeds

- Random SNP subsets: `shuf -n 100000` (unseeded; GNU shuf uses random source).
- ADMIXTURE seeds: `-s ${RANDOM}` per run (unseeded; not reproducible without logs).
- Python `common.ipynb`: `np.random.seed(42)`, `random.seed(42)`. Not used by any ADMIXTURE computation (no python-side randomness recorded).

### 3.6 Outputs

- `2_Results/cve/Ag1000gCM_PopGen.CV.txt` (501 lines: header + 500 entries), `2_Results/cve/Cross_validation_error_data_admixture.csv` (same 500 rows as CSV with index).
- `2_Results/output/r10/`: 500 `.P`, 500 `.Q`, 500 `.out` (admixture logs), 10 plink `.log`, 10 x plink bed sets (F1..F10), `.nosex` and `.fam`/`.bim`; 2 pong_output_2025-07-22 dirs (`pong_output_2025-07-22_09h06m06s`, `..._09h09m37s`).
- `2_Results/output/mainviz_2025-6-22_9h10m29s_pong.{pdf,png}` and `mainviz_2025-6-22_9h10m32s_pong.svg` (filename dates 2025-6-22; mtime 2025-07-22).
- `2_Results/figures/`: `Cross_validation_error_admixture.png`, `Cross_validation_error_and_CVE_difference_with_previous_K.png`, `cve_analysis_publication.{html,pdf}`, `cve_violinplot.{png,pdf}`, `cve_violinplot_publication.html`.
- `2_Results/population.txt` (249 lines, tab-separated, CRLF line endings; first line `AN0222-C<TAB>Daiguene`).

### 3.7 Most recent / most complete

- Most recent: `20250829_CVE_Admixture.ipynb` (mtime 2025-11-24) and `common.ipynb` (2025-11-20). CV.txt has the full 5 x 10 x 10 grid.
- Most complete pipeline: `20250721_Admixture.ipynb` (covers all steps) + `admixture.sh` (same as its embedded script).
- Latest runs in `output/r10`: directories are dated 2025-07-22 (pong) and files 2025-08-29.

### 3.8 Contradictions and dead code (4_ADMIXTURE)

1. Hard-coded paths: `/Users/loictalignani/...` in `20250721_Admixture.ipynb` (cell 2 VCFPATH); `/Users/loic/...` in CVE notebook and in cells 33-35 of 20250721; `${HOME}/research/...` in cells 33 and 50; SLURM path `/shared/projects/invalbo/...` in admixture.sh.
2. `pong` inputs missing from the tree: cell 55 copies `../../pong_pop_order_expandednames.txt` and `../../color_list_10.txt` (relative to `output/r10`, i.e. `2_Results/`); neither file is in `2_Results/`. Cell 58 uses `--color_list color_list.txt` which is never copied. Cell 50 writes `converted_data.ind2pop` and cell 52 writes `CMgam.multiplerun.r10.Qfilemap`; neither file is in `output/r10/`.
3. `cut -d' ' -f2 ../../population.txt` (cell 50): `population.txt` is tab-separated (verified with od); `cut -d' '` on it returns whole lines (including `\r`), so `converted_data.ind2pop` would not contain just population names. Not verified against actual output (file not present).
4. Cell 38 and 40 (commented): `cut -d' ' -f2 ../../population.txt > westaf.ind2pop` and a `senegalomics.Qfilemap` builder; both commented out, and `K {1..12}` loop in cell 40 is never run.
5. Cells 31 (commented test loop) and 42 (commented cp) are dead.
6. Notebook comment on CV R plotting (cell 47) refers to `/home/loic/git/Amplicon_panel/...` (another project path).
7. CVE notebook cell 13: the first violin block (lines 7-39) is inside a triple-quoted string (disabled); the second `fig.add_trace` (line 125) and `write_image` / `write_html` calls (lines 164-166) are live. Cell 12 writes `cve_analysis_publication.png` in cwd (not in figures/), plus `path1` into figures/.
8. CVE notebook uses `fig.write_image`, which needs the kaleido backend (not declared anywhere in the folder).
9. `admixture.sh` header says to run `sbatch admixture.sh ${K}` for K in 1..5; array `--array=1-10` maps to F; the `F` / `K` / `r` naming is only defined by filenames. `admixture.sh` uses `scp` to a hard-coded local path (`path_to_save`) which assumes SLURM home.
10. `4_ADMIXTURE/README.md` is empty (0 bytes).
11. `common.ipynb` (ADMIXTURE) defines `plot_pca_coords` and `fig_pca`, but no PCA is computed in ADMIXTURE; this is copy-paste from 3_PCA common.
12. Population labels: 12 populations in ADMIXTURE common vs. 4 in 3_PCA; population file `population.txt` (249 lines) vs. `samples.all.div.csv` metadata (not compared).

---

## 4. Cross-cutting facts (for later decisions, not decisions)

- Shared input VCF family: `D0/vcf/biallelic/CMgam/...CMgam.acc.{3L,3R}.vcf.gz` (2025 PCA, ADMIXTURE) vs `...CMgam.{2L,2R,3L,3R,X}.vcf.gz` (2026 zarr_v3) vs `D0/bcf/...CMgam.{chrom}.bcf` (LocalPCA). Three naming families.
- Zarr formats: v2 (2025 PCA, `D0/zarr/`) and v3 (2026, `D0/zarr_v3/`).
- Seeds: only `common.ipynb` (42) in 3_PCA and ADMIXTURE; LocalPCA has none; ADMIXTURE replicates and subsets are unseeded.
- Tools mixed: `allel`/`allel2`, `zarr` v2/v3, R 4.3.1 (SLURM) / R 4.5 (renv), plink 1.9 and vcftools for LD in ADMIXTURE but scikit-allel `locate_unlinked` in PCA.

## 5. Open items (not resolved from files alone)

- Launcher for run 198292 (1k maf) is not in the folder.
- `pong` colour and order files are referenced but absent.
- Upstream MAF filtering behind `*.maf01.bcf` (LocalPCA) and `samples.meta.*` files are not in this folder.
- Whether `2_Results/` in LocalPCA (198292 outputs) was produced by the newest `LocalPCA_artwork.ipynb` or by an older version: not checkable from code.
