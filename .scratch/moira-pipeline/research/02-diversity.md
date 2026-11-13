# 02 - Legacy Diversity analyses inventory

Ticket: `/Users/loic/moira/.scratch/moira-pipeline/issues/02-inventory-diversity.md`

## Scope and method

- Read-only. Nothing under `/Users/loic/research/` was modified and no code was run.
- Shorthand used below:
  - `B` = `/Users/loic/research/project/Ag1000gCM_PopGen/SNP_analyses/1_Analyses`
  - `D` = `/Users/loic/research/project/Ag1000gCM_PopGen/SNP_analyses/0_Data`
  - `M` = `/Users/loic/research/project/Ag1000gCM_PopGen/SNP_analyses/Metadata`
- Notebooks: code cells only (markdown ignored). Long notebooks were scanned with grep for parameters, paths, and outputs, not read line by line.
- `.py` and `.sh` files were read directly where they were short enough, otherwise grepped.
- Skipped: `renv`, `B/6_GeneticDiversity/1_Scripts/OLD_SCRIPTS/` (except `OLD_fst_pairwise_analysis.ipynb`, checked for provenance), `B/8_FROH_LD_decay/1_FROH/1_Scripts/old/`.
- Results and figures were checked by listing, headers, and value counts only.
- Dates are the `YYYYMMDD` filename prefixes.
- Both `B/6_GeneticDiversity/README.md` and `B/8_FROH_LD_decay/README.md` are 0 bytes. `B/8_FROH_LD_decay/2_LD_decay/README.md` (262 lines) is the only substantive README in scope.

## Summary by analysis

| Analysis | Versions in scope | Most recent / most complete (by content) | sgkit? |
|---|---|---|---|
| Pi, Watterson theta, Tajima D (scikit-allel, accessible-site windows) | 5 notebooks (20250729, 20250903, 20251009, 20251203) + 4 generator notebooks + `calculate_Pi_phase{1,2}.py` + `genetic_diversity_{all_populations,boxplots}.py` | `20251009_..._phase2_AR1.ipynb` (full genome, all three statistics); `20251203_..._chrom3_free` is the newest but only covers the free chrom 3 arms | no |
| Pi (vcftools, SNP windows) | `20250904_Pi_calculation_vcftools.ipynb`, `20250922_Pi_boxplot_vcftools.ipynb`, `pi_results/analyze_pi.py` | Only version; 3L/3R only | no |
| Fst | `20260113_vcftools_fst_analysis.sh`, `fst_analysis_simple.py` (undated), `20260105_Fst_AllPopulations_sgkit.ipynb`, `OLD_SCRIPTS/OLD_fst_pairwise_analysis.ipynb` (provenance only) | `fst_analysis_simple.py` produces non-degenerate output; `20260113` .sh is newest but its committed z-score output is all zeros | **yes, the sgkit notebook only** |
| Doubleton sharing | `20260105_Doubleton_sharing_AllPopulations.ipynb`, `doubleton_sharing_analysis.py` | `doubleton_sharing_analysis.py` (same date, no diagnostic branches); input differs from the notebook | no |
| ROH / FROH | `20251215_Get_ROH_FROH.ipynb`, `20251216_Get_ROH_FROH_optimized.ipynb`, `get_roh.py`, `get_roh_optimized.py`, `run_roh_optimized.sh`, `roh_mhmm.ipynb`, `Ag1000G_data.ipynb`, 4 validation/fix scripts | `20251216` optimized notebook + `get_roh_optimized.py` v2.0 | no |
| LD decay | `20250105_LD_decay_AllPopulations.ipynb`, `20251215_LD_decay.ipynb` (different dataset), `20251216_LD_decay_Cameroon.ipynb`, `filter_vcf_for_ld.sh`, `vcf_to_zarr_chrom3.py`, `prepare_ld_dataset.sh` | `20251216_LD_decay_Cameroon.ipynb` (matches the LD README) | no |

## 1. Pi, Watterson theta, Tajima D: scikit-allel windowed (`B/6_GeneticDiversity/1_Scripts`)

### Shared pattern (all notebook versions)

- `%run common*.ipynb` then `%run imports.ipynb`. The configs set `np.random.seed(42)` and `random.seed(42)`. The statistics are deterministic, so the seed has no effect on them.
- A `cache_hdf5` decorator writes an HDF5 cache keyed by `window/chrom/pop` only. The cache key does not include the phase, the input zarr, or the accessibility file. Calls use `dry=True, skip=True`.
- Windows are built from accessible sites: `pos_accessible = np.nonzero(is_accessible)[0] + 1`, then `allel.moving_statistic(pos_accessible, lambda v: [v[0], v[-1]], size=window)`. Windows are therefore base-pair windows of accessible sequence.
- Pi: `allel.windowed_diversity(pos, ac, size=None, windows=..., is_accessible=...)`.
- Theta: `S / a1` (harmonic number), then `allel.per_base(..., is_accessible)`.
- Tajima D: computed by hand from the Tajima (1989) constants (`a1, a2, b1, b2, c1, c2, e1, e2`). See `20251009` cells around lines 1013-1072 of the extracted code.
- Boxplots use `min_n_bases=1` and `ylim=(0, 0.025)`. Boxplot window is 20000 in every version.
- Input accessibility: `D/accessibility/accessibility.h5` (phase 2 and the 20250729 / 20251203 versions) or `D/accessibility/phase1.ar3/accessibility.h5` (phase 1).
- Population sample sizes: phase 1 uses `M/samples.meta.phase1.ar3.txt` (tab, 9 pops with codes AOM, BFM, GWA, GNS, BFS, CMS, UGS, GAS, KES). Phase 2 and the 20250729 / 20251203 versions use `M/samples.all.div.csv` (comma, 18 pops).

### Notebook versions

| File | Input (genotype / allele counts) | Accessibility | Pi / theta / Tajima windows (bp) | Outputs in `B/6_GeneticDiversity/2_Results` | Notes |
|---|---|---|---|---|---|
| `20250729_Diversity_multiallelic_analysis.ipynb` | `D/zarr/AG1K_all_chroms_multiallelic_acc.zarr`; `D/zarr/multiallelic_allele_counts_AG1K_all_chroms_acc.zarr`; samples `M/ag1000g.samples.meta.for.diversity.csv` (`;`) then `samples.all.div.csv` | `accessibility.h5` | pi 2000/5000/10000/20000; theta 2000-20000; Tajima 5000/10000/20000; boxplots 20000 | none of its h5 / png names exist in `2_Results` (only phase-suffixed ones do) | No phase in the name; uses `pyfasta` |
| `20250903_Diversity_multiallelic_analysis_phase1_AR3.ipynb` | `D/zarr/ag1000g.phase1.ar3.pass` (consolidated); `D/zarr/ag1000g.phase1.ar3.pass_allele_counts.zarr` | `phase1.ar3/accessibility.h5` | pi 10000/20000; theta 2000-20000; Tajima 5000-20000 | `data/*phase1_ar3*.csv`, `data/pi.windows_eqaccess_multiallelic_snps_phase1.ar3.h5`, `figures/*phase1_ar3*` | `%run common_phase1_ar3.ipynb`; contains an ftp download helper |
| `20251009_Diversity_multiallelic_analysis_phase2_AR1.ipynb` | Downloads AR1 zarr zips from `ftp://ngs.sanger.ac.uk/production/ag1000g/phase2/AR1/variation/main/zarr/` into `D/zarr`; `zarr.open_consolidated(D/zarr/ag1000g.phase2.ar1.pass)`; `D/zarr/ag1000g.phase2.ar1.pass_allele_counts.zarr` | `accessibility.h5` | pi 10000/20000; theta 2000/5000/10000/20000; Tajima 5000/10000/20000; boxplots 20000 for 2L, 2R, 3L, 3R, X | `data/*phase2_ar1*.csv`; `pi.windows_eqaccess_multiallelic_snps_phase2.ar1.h5`; `theta.windows_eqaccess_multiallelic.h5`; `Tajimas_D.windows_eqaccess_multiallelic.h5`; `figures/*phase2*` | Most complete for full genome. Cells with `exec_count=None` at 78, 117, 118, 119. Cell 119 is a zarr v2-to-v3 conversion attempt |
| `20251203_Diversity_multiallelic_analysis_phase2_AR1_chrom3_free.ipynb` | `D/zarr/AG1K_chrom3_free_multiallelic_acc.zarr` (only 3L and 3R inside); `D/zarr/multiallelic_allele_counts_AG1K_chrom3_free_acc.zarr` | `accessibility.h5` | same as 20251009 | `*_phase2_ar1_free*` | `chromosomes = 2R, 2L, 3R, 3L, X` (cell 12, loops at lines 98, 390, 578) while the input holds only 3L and 3R. Inference: the 2R/2L/X iterations would fail or be skipped; results exist only for 3L and 3R. Large zarr v2/v3 debugging block near the end |

### Generator notebooks (VCF to zarr)

- `20250730_Generate_multiallelic_acc_data_for_diversity.ipynb`: input `D/vcf/multiallelic/ag1000g.phase2.ar1.pass.{2L,2R,3L,3R,X}.vcf.gz`. Writes per-chromosome zarrs (inconsistent suffixes: `2L_..._acc.zarr` vs `2R.acc.zarr`), then merges into `AG1K_all_chroms_multiallelic_acc.zarr` and writes allele counts. `FILTER_PASS` is stored but no filter is applied. A grep found no accessibility or region filter. The meaning of `acc` in the names is undocumented.
- `20250730_Generate_multiallelic_data_for_diversity_chrom3_free.ipynb`: input `D/vcf/multiallelic/ag1000g.phase2.ar1.pass.3L.15M-41M.vcf.gz` and `ag1000g.phase2.ar1.pass.3R.1M-37M.vcf.gz`. Output `AG1K_chrom3_free_multiallelic_acc.zarr`.
- `20250903_Generate_multiallelic_filtered_data_for_diversity.ipynb`: input `D/vcf/multiallelic/ag1000g.phase2.ar1.pass.{chrom}.vcf2npy_filtered.vcf.gz`, output `*_vcf2npy.zarr`. The origin of the `vcf2npy_filtered` VCFs is not in any file reviewed. A grep of `6_GeneticDiversity/1_Scripts` found no other reference to `vcf2npy`. Its outputs are not used by the phase 1 or phase 2 diversity notebooks as far as the grep shows.

### Scripts (`B/6_GeneticDiversity/1_Scripts/*.py`)

- `calculate_Pi_phase1.py` (566 lines): script port of the phase 1 notebook, pi only (no theta or Tajima). Output names end in `_test` (`*_ar3_test.h5`, `*_phase1_ar3_test_*.csv`, `*phase1_test.png`), so it is a test artefact. Population names are the 9 phase 1 codes. Many unused imports (`ipytree`, `petlx`, `humanize`) and commented-out imports (`pysam`, `vcf`, `anhima`).
- `calculate_Pi_phase2.py` (587 lines): diff against phase 1 shows it is the chrom 3 free variant (`chromosomes = '3R', '3L'`, `AG1K_chrom3_free_*` zarrs, `*_phase2_ar1_free*` outputs). Despite the name, it is not the full AR1 analysis.
- `genetic_diversity_all_populations.py` (482 lines): docstring says "biallelic zarr", code loads `D/zarr/AG1K_chrom*_multiallelic(.)acc.zarr`. Uses `allel.position_windows` with 20000 bp non-overlapping windows (no accessibility), `allel.sequence_diversity` (no `is_accessible` argument), `allel.tajima_d`, `allel.watterson_theta`. Metadata: `M/samples.meta.txt` (tab). Outputs under `figures/`: `genetic_diversity_all_populations_{raw_results.csv, summary.txt, boxplots.png/pdf}`.
- `genetic_diversity_boxplots.py` (389 lines): docstring says "multiallelic", code loads `CMgam_{chrom}_biallelic_nofilter.zarr` (Cameroon only). Same window logic as above. Outputs `figures/genetic_diversity_{raw_results.csv, summary.txt, boxplots}`.
- `create_separate_boxplots.py` (91 lines): plotting function for pi, Tajima D, and theta. Saves PNG (dpi 150) and PDF.
- `create_filtered_metadata.py` (79 lines): writes `M/samples.meta.filtered.txt` and `M/samples.meta.ordered.txt`. Relabels by `location`: `Gado Badzere` and `Zembe Borongo` become `Gado_Badzere`. See contradictions in section 8.
- `test_*.py` (6 files: `test_all_populations`, `test_corrected`, `test_genetic_diversity`, `test_separate_boxplots`, `test_single_chrom`, `test_zarr_loading`): ad hoc single-chromosome runs and zarr-open checks. They write `figures/test_*_X_results.csv`. Treat as scratch.

## 2. Pi via vcftools (SNP windows)

- `20250904_Pi_calculation_vcftools.ipynb` (French comments):
  - Input: `D/vcf/multiallelic/ag1000g.phase2.ar1.pass.{3L,3R}.vcf.gz`. The list in cell 1 also has a commented-out list with all five chromosomes.
  - Samples: `M/samples.all.div.csv` through awk (`$2` = `ox_code`, `$4` = `population`).
  - 18 populations are hard-coded.
  - Command: `vcftools --gzvcf ... --keep <pop>_samples.txt --window-pi 20000 --out ...` with `2>/dev/null` (stderr hidden).
  - Window is 20000 SNPs, not bp. No accessibility filter.
  - Output: `2_Results/pi_results/{chrom}_{pop}.windowed.pi` plus a summary CSV of per-file mean pi (NaN and zero excluded).
  - Writes `temp_pop_files/` (18 sample lists) inside the source tree.
- `20250922_Pi_boxplot_vcftools.ipynb`: reads `pi_results/{chrom}_{pop}.windowed.pi`; writes `figures/pi_boxplot_vcftools.png` (dpi 900) and `.pdf`.
- `2_Results/pi_results/analyze_pi.py` (170 lines): summarises `.windowed.pi` into `compiled_pi_data.csv`.
- Only 3L and 3R are present in `pi_results/`.

## 3. Fst

- `20260113_vcftools_fst_analysis.sh` (449 lines; header says 2025-01-13, filename 2026-01-13):
  - Input: `D/vcf/biallelic_accessible/ag1000g.phase2.ar1.pass.biallelic.{3L,3R}.filtered.vcf.gz` (from `filter_vcf_by_accessibility.sh`). Metadata: `M/samples.all.div.csv`.
  - Populations with at least 10 samples (`min_samples = 10`). That drops GNcol (4) and GQgam (9), leaving 16 populations, which matches the 16-column result headers.
  - Regions: 3L 15-41 Mb split into 5 sub-windows; 3R 1-37 Mb split into 4.
  - Per region: `bcftools view -r` then `vcftools --weir-fst-pop` (Weir and Cockerham). Pairwise Fst = weighted mean across regions by `n_sites`.
  - SE is a placeholder: `se = max(fst / 10.0, 0.001)`. Z-score is therefore `fst / se = 10` for any Fst of at least 0.0001. The z-score is not a test statistic in this script.
  - Outputs: `fst_AllPopulations_chrom3_vcftools.csv` and `zscore_AllPopulations_chrom3_vcftools.csv` (tab-separated), plus heatmaps.
  - Committed result: `2_Results/zscore_AllPopulations_chrom3_vcftools.csv` has 256 cells, all `0.0`. `fst_AllPopulations_chrom3_vcftools.csv` is absent. Stderr is suppressed, so a silent failure is plausible (inference).
- `fst_analysis_simple.py` (250 lines, undated):
  - Docstring says it is "based exactly on `OLD_SCRIPTS/OLD_fst_pairwise_analysis.ipynb`" and uses `samples.meta.ordered.txt`. Code loads `M/samples.meta.filtered.txt`. Contradiction.
  - Input: `D/zarr/sanger_biallelic/ag1000g.phase2.ar1.pass.biallelic` (consolidated).
  - Regions: 3R 1-37 Mb and 3L 15-41 Mb ("free" regions).
  - Ascertainment: segregating in both populations and biallelic.
  - `allel.blockwise_hudson_fst(ac1, ac2, blen=10000)` gives Fst and block SE.
  - Writes `2_Results/fst_AllPopulations_chrom3.csv`, `fst_se_AllPopulations_chrom3.csv`, `zscore_AllPopulations_chrom3.csv`. Figure is `figures/fst_AllPopulations_corrected.{png,pdf}`.
  - Population order list uses the label `"Gado Badzere"` (space).
  - Z-score output is non-degenerate: 240 of 256 cells are non-zero, values 4.3 to 66.4.
- `20260105_Fst_AllPopulations_sgkit.ipynb`: see section 7.
- `OLD_SCRIPTS/OLD_fst_pairwise_analysis.ipynb` (provenance only): `allel.blockwise_hudson_fst` on the phase 2 common config. Writes figures to `../artwork`. No CSV output in its code cells.
- Result files with no writer found among the scripts in `6_GeneticDiversity/1_Scripts`: `fst_AllPopulations.csv` (17 populations incl. GNcol, GQgam), `fst_AllPopulations_original.csv`, `fst_AllPopulations_corrected.csv`, `fst_AllPopulations_corrected2.csv` (14 columns, includes a `CMgam` label that is not a current population), `fst_AllPopulations_chrom3_euch_regions.csv`, `zscore_AllPopulations_chrom3_euch_regions.csv`. Separators and labels also differ between files (comma vs tab; `Gado Badzere` vs `Gado_Badzere`).

## 4. Doubleton sharing

- `20260105_Doubleton_sharing_AllPopulations.ipynb` (21 code cells):
  - Input: VCFs from `D/vcf/biallelic_accessible/` converted to zarr. Outputs `D/zarr/chrom3L_15M-41M_biallelic_acc.zarr`, `D/zarr/chrom3R_1M-53M_biallelic_acc.zarr`, and `D/zarr/combined_chrom3_15-41M-1-37M_biallelic_acc.zarr`. Note: the 3R zarr name says 53 Mb, the filter script says 37 Mb (contradiction).
  - Metadata: `M/samples.meta.filtered.txt`. Populations need at least 15 samples (`min_samples = 15`).
  - Subsampling: `n = min` population size among retained populations. Sampled with `random.sample`, seed 42 per chromosome. With the on-disk metadata, n = 24 (FRgam is the smallest retained population). This is my computation from the metadata counts.
  - Doubleton definitions printed side by side: "original 2015" = `max_allele == 1 & min(ac[:, :2]) == 2`; "current" (ALT-only, no hom-alt); a segregating filter; and a coverage filter. `loc_dbl` used is the coverage-filtered one.
  - Coverage threshold: `total_calls = ac_sub.sum(axis=1)` compared with `len(sidx) * 0.8`. `ac_sub.sum` counts alleles (about 2 per called diploid), so `0.8 * n` allele counts is about 40% of diploid individuals. Appears to be an allele-vs-individual units mismatch; verify.
  - Pairwise: `allel.pairwise_distance(gn, _dbl_count, chunked=True)` on a dask genotype array.
  - Outputs: `figures/doubletons_sharing_AllPopulations_{clean,with_f2}.{png,pdf,jpeg}`.
- `doubleton_sharing_analysis.py` (395 lines):
  - Input: `D/zarr/sanger_biallelic/ag1000g.phase2.ar1.pass.biallelic` (consolidated). Different from the notebook.
  - Regions: 3L 15-41 Mb and 3R 1-37 Mb.
  - Min 15 samples, seed 42, same subsampling.
  - Only the coverage plus segregating definition remains (diagnostic branch removed).
  - Figures: `figures/doubletons_sharing_AllPopulations{,_with_f2,_clean}.{png,pdf,jpeg}` at dpi 600.
  - Docstring references `20260105_Doubleton_Sharing_AllPopulations.ipynb` (different case from the actual filename).

## 5. ROH and FROH (`B/8_FROH_LD_decay/1_FROH`)

### Shared method

- Tools: scikit-allel `roh_mhmm` (and `roh_poissonhmm` as a selectable alternative), zarr, h5py, `multiprocessing` (optimized only). `hmmlearn` is imported but the code uses allel's HMM.
- Parameters, identical in `get_roh.py`, `get_roh_optimized.py`, and the notebooks: `phet_roh=0.0015`, `phet_nonroh=(0.0025, 0.01, 0.0015)`, `transition=1e-6`, `min_roh=100000` (100 kb), `is_accessible` from `accessibility.h5` per chromosome, `contig_size = last position of each BED feature`.
- Regions: `1_Scripts/pericentromeric.bed` lists 2L 5 Mb to 49.36 Mb, 2R 1 to 58 Mb, 3L 5 Mb to 41.96 Mb, 3R 1 to 53.2 Mb. These are the regions kept, not the pericentromeres. The file name is misleading (contradiction).
- FROH per sample: unweighted mean of the per-feature `froh` values across BED features.
- Counts: non-marginal ROH above 100 kb (`is_marginal == False & length > 100000`), summed as `sum_ROH_100kb`.
- Input: `D/zarr/AG1K_all_chroms_multiallelic_acc.zarr`. This is the multiallelic zarr, not biallelic.
- Sample list: `1_Scripts/all_samples.txt` has 1142 lines. `2_Results/ag1000g/` has 3430 files, which is 1145 unique sample stems. Not reconciled.

### Versions

| File | Role | Parameters / paths | Outputs | Notes |
|---|---|---|---|---|
| `20251215_Get_ROH_FROH.ipynb` | Per-sample loop calling `get_roh.py` via `%run`; merges results; plots | Output `2_Results/chrom3/`; `--keep` per sample | `chrom3/20251215_runs_of_homozygosity.csv` (dir not in repo); figures `20251215_Suppl_...jpg` and `20250113_Suppl_...pdf` | Figure name date (20250113) does not match the notebook date. Cells around 177-232 merge with ROH results from the external `bwambae` project tree (not in this repo). Cells with `exec_count=None` |
| `20251216_Get_ROH_FROH_optimized.ipynb` | Writes `all_samples.txt`; runs `get_roh_optimized.py` via `subprocess` with `--jobs 4`; summarises | Output `2_Results/optimized_run/` | `optimized_run/all_samples.{roh,froh}.txt`, `20251216_runs_of_homozygosity_optimized.csv`, `20251216_FROH_results_optimized.png` | Most recent and most complete ROH notebook |
| `get_roh.py` (v1.0, 199 lines) | One sample per call; `-m mhmm\|poisson`; `--keep` one sample; chromosomes `2L 2R 3L 3R X` | `random.seed(42)`, `np.random.seed(42)` (no stochastic step found) | `<out>.roh.txt`, `<out>.froh.txt` | Chromosome list includes X, which is not in `pericentromeric.bed` |
| `get_roh_optimized.py` (v2.0, 288 lines) | `multiprocessing.Pool`; default jobs `min(cpu_count, 8)`; data loaded once; iterates BED keys | Same parameters; `--accessible`, `--keep` (list), `-o` | `<out>.roh.txt`, `<out>.froh.txt` | README claims "10-50x speedup"; no benchmark found in the files reviewed |
| `run_roh_optimized.sh` | Wrapper | Output dir `optimized_$(date +%Y%m%d_%H%M%S)`; default jobs 4 | Creates timestamped dirs | `2_Results/optimized_20260114_103126/` exists and is **empty** |
| `roh_mhmm.ipynb` | Exploratory per-sample ROH plots | `compute_roh` defaults `phet_roh=0.001`, `phet_nonroh=(0.0025, 0.01)`; the call passes `0.0015` and a 3-tuple. Paths under the external `bwambae` tree | None into the pipeline | Defaults contradict the call. Not part of the optimized pipeline (as far as read) |
| `Ag1000G_data.ipynb` | Exploratory: loads metadata and zarr, `np.random.seed(42)` | `M/ag1000g.samples.meta.for.diversity.csv` | None into the pipeline | |
| `validate_correction.py`, `validate_merge.py`, `final_validation.py`, `fix_merged_data.py` (headers dated 2025-01-14) | Patch and validation | Reference `2_Results/optimized_20251216_143739/` and `optimized_run/merged_all_samples.*`; neither exists in the repo | `fix_merged_data.py` replaces Cameroon rows in the merged file with the `ag1000g/` per-sample results | Indicates the optimized run's Cameroon output was known to be wrong and was patched by copying. The root cause is not documented in the files reviewed |

- `2_Results/ag1000g/`: per-sample `.csv`, `.roh.txt`, `.froh.txt` (1142 to 1145 sample IDs, see above).
- `1_Scripts/.debug/`: test outputs (`test_final`, `test_leak_fix`, `test_output`, `test_debug`) and `test_optimization.py`. The "leak_fix" name suggests a memory fix; no changelog found.
- `1_Scripts/test_fix.txt`, `test_corrected_fix.*`: scratch outputs.
- `1_Scripts/.claude/settings.local.json` present (config, not read).
- `1_Scripts/old/` has two notebooks (AB, AG, PEST runs); skipped per ticket.

## 6. LD decay (`B/8_FROH_LD_decay/2_LD_decay`)

### Shared algorithm (all notebook versions)

- Cython `pdiff_int32` for pairwise distances.
- r² by `allel.rogers_huff_r(gnr)**2`.
- Random window starts via `np.random.randint` (seeded 42 at the top of each notebook).
- Permutation baseline: `permute=True`, `window_size=30`, `window_step=1`, `n_rep` 100 (20250105) or 200 (20251216).
- Distance bins: `np.logspace(1, log10(xmax), nbin)` with `scipy.stats.binned_statistic(mean)`. `nbin=200` in both maintained notebooks; `nbin=400` in 20251215.
- Corrected LD = binned mean r² minus baseline.
- MAF filter inside `snp_ascertainment`: `(ac.max_allele() == 1) & (af[:, :2].min(axis=1) > min_maf)`. Strict `>` against 0.1.

### Pipeline scripts

- `filter_vcf_for_ld.sh`: `bcftools view --include 'MAF>=0.10' --regions 3L:5000000-41963435` and `3R:1-53000000`, from `D/vcf/biallelic/ag1000g.phase2.ar1.pass.biallelic.{3L,3R}.vcf.gz`. Output to `D/temp_processing`. No accessibility mask. MAF is computed across all samples (bcftools), not per population.
- `vcf_to_zarr_chrom3.py` (175 lines): `allel.vcf_to_zarr` for each filtered VCF, then combines into `D/zarr/biallelic_chrom3_maf10_ld_decay.zarr` (removes existing dir first). Header says "Based on `20240115_Generate_biallelic_chrom3_maf_dataset.ipynb`", which is not in the repo.
- `prepare_ld_dataset.sh`: runs the filter script then the Python conversion.

### Notebook versions

| File | Input | Populations | Windows (SNPs) and reps | Outputs in `2_LD_decay/2_Results` | Notes |
|---|---|---|---|---|---|
| `20251216_LD_decay_Cameroon.ipynb` | `D/zarr/biallelic_chrom3_maf10_ld_decay.zarr`; `M/samples.all.div.csv` | Daiguene, Mayos, Gado_Badzere | sizes 50, 100, 200, 400, 800, 1600 (step `x//50`); reps 2000, 2000, 1000, 1000, 500, 500 | `Cameroon_ld_decay_chrom3.csv` (tab), `Cameroon_ld_decay_chrom3{,_combined}.{png,pdf}` | Most recent. Matches the LD README |
| `20250105_LD_decay_AllPopulations.ipynb` | Same zarr | All populations from metadata (18) | sizes 50, 100, 200, 400 (step `x//50`); reps 1000, 1000, 500, 500; baseline `n_rep=100` | `AllPopulations_ld_decay_chrom3.csv` (tab), `AllPopulations_ld_decay_chrom3_by_chromosome` and `_combined` | Filename date (2025-01-05) is earlier than the 20251216 notebook; creation order of the zarr relative to these is not clear. Sizes capped at 400, README says 50 to 1600 |
| `20251215_LD_decay.ipynb` | **Different dataset**: `/Users/loictalignani/.../bwambae/.../biallelic_AGC.AB.AG.AR.chrom3_maf_dataset` (external tree); `samples.meta.ABAGAGC.GQ20.txt` | Not Cameroon AR1 | sizes 100 to 12800 (8 sizes); reps has 13 entries (`zip` uses the first 8); `min_maf=0.1` hard-coded in `compute_ld_dist_multi` | Written to the external `bwambae` tree (`AGC.AB.AG.AR_ld_decay.csv`, `ld_decay.pdf/jpg`); none in this repo | Uses 3R only in the position and genotype lines. Not reproducible from this repo |
| `common_phase2_ar1.ipynb` (LD copy) | n/a | n/a | n/a | n/a | Identical to the copy in `6_GeneticDiversity/1_Scripts` (same md5) |
| `imports.ipynb` (LD copy) | n/a | n/a | n/a | n/a | md5 differs from the copies in `6_GeneticDiversity/1_Scripts` and `8/1_FROH/1_Scripts` (those two match each other) |

- `2_LD_decay/README.md` (262 lines) describes the pipeline and the Cameroon notebook. Its parameters are: MAF at least 10%, sizes 50 to 1600, reps 2000 to 500.
- Output CSV columns (`distance`, `ld`, `pop`, `chrom`) claimed in the README were not verified against the CSVs.

## 7. sgkit: flagged (discard candidate)

- Only `6_GeneticDiversity/1_Scripts/20260105_Fst_AllPopulations_sgkit.ipynb` imports sgkit (`import sgkit as sg`, line 13) and xarray. A grep across `6_GeneticDiversity` and `8_FROH_LD_decay` found no other sgkit use.
- What it does: input `D/zarr/combined_chrom3_15-41M-1-37M_biallelic_acc.zarr` (line 71). Regions 3L 15-41 Mb and 3R 1-37 Mb (lines 280, 285). `sg.window_by_variant(size=BLEN)` with `BLEN = 10000` (line 95), then `sg.Fst(estimator='Hudson')`. Per-pair Fst is the mean over windows; SE is `std / sqrt(n_windows)`, which treats windows as independent. Z = Fst / SE. Samples need at least 10 per population.
- Outputs: `2_Results/fst_AllPopulations_chrom3_sgkit.csv` (tab), `2_Results/zscore_AllPopulations_chrom3_sgkit.csv` (tab), `figures/fst_zscore_AllPopulations_chrom3_sgkit.{png,pdf}`. Nothing else in scope depends on these.

## 8. Contradictions (not resolved)

1. **Population labels.** `Gado Badzere` (space) appears in `M/samples.meta.filtered.txt`, in the `populations_ordered` list of `fst_analysis_simple.py`, and in the header of `2_Results/zscore_AllPopulations_chrom3.csv`. `Gado_Badzere` (underscore) appears in `M/samples.all.div.csv` (95 samples), in `create_filtered_metadata.py`, and in most notebooks.
2. **Population sizes depend on which metadata file a script uses.** Daiguene: 86 (`samples.all.div.csv`) vs 94 (`samples.meta.filtered.txt`). Mayos: 70 vs 105. Gado_Badzere: 95 vs 90. Counts from the metadata files directly.
3. **On-disk `samples.meta.filtered.txt` does not match `create_filtered_metadata.py`.** The script writes `Gado_Badzere`; the file on disk has `Gado Badzere`. The file was not produced by the current script, or the script was changed afterwards.
4. **`fst_analysis_simple.py` docstring** says `samples.meta.ordered.txt`; code loads `samples.meta.filtered.txt`.
5. **`CMgam`** appears as a population label in `fst_AllPopulations_corrected2.csv` and as an input prefix in `genetic_diversity_boxplots.py`. `CMgam` is not a label in `samples.all.div.csv`. `M/CMgam.csv` and `M/CMgam_filtered.csv` exist but were not reviewed.
6. **3R extent.** Fst, doubleton, and sgkit use 1-37 Mb. LD (`filter_vcf_for_ld.sh`, README), and the `pericentromeric.bed` ROH file use 1-53 Mb (53.2 Mb in the BED). The doubleton notebook's zarr name says 1M-53M.
7. **`pericentromeric.bed`** lists regions to keep (see section 5).
8. **Pi window definitions** differ: vcftools `--window-pi 20000` (SNPs); scikit-allel accessible-site windows of 10000 or 20000 bp; position windows of 20000 bp in `genetic_diversity_*.py`.
9. **Theta and Tajima windows** differ from pi (theta 2000-20000, Tajima 5000-20000, pi 10000-20000 in the phase 2 notebook).
10. **Theta and Tajima HDF5 filenames are identical in phase 1 and phase 2** (`theta.windows_eqaccess_multiallelic.h5`, `Tajimas_D.windows_eqaccess_multiallelic.h5`), and the cache key contains no phase or input identifier. Cross-phase cache reuse would be silent.
11. **`calculate_Pi_phase2.py`** is a chrom 3 free variant, not the phase 2 AR1 analysis.
12. **`genetic_diversity_all_populations.py`** docstring says biallelic; it loads multiallelic. **`genetic_diversity_boxplots.py`** docstring says multiallelic; it loads a biallelic `nofilter` zarr.
13. **vcftools Fst** placeholder SE (`fst / 10`) makes the z-score constant at 10; the committed z-score file is all zeros.
14. **Doubleton input**: the notebook uses the combined `biallelic_acc` zarr; the `.py` uses `sanger_biallelic` consolidated zarr. Same date, different input.
15. **Doubleton coverage threshold** appears to compare allele counts with a number of individuals (see section 4).
16. **LD MAF**: README says MAF at least 10%; code uses strict `> 0.1` per population, after a global `MAF>=0.10` bcftools filter.
17. **LD window sizes**: README 50 to 1600; `20250105` uses 50 to 400.
18. **LD `20251215`** has 13 `n_reps` entries for 8 window sizes; `zip` silently drops the extra entries.
19. **ROH `roh_mhmm.ipynb`** defaults differ from its own call arguments (`phet_roh` 0.001 vs 0.0015; `phet_nonroh` 2-tuple vs 3-tuple).
20. **Figure names** in `20251215_Get_ROH_FROH.ipynb` embed date 20250113 for the PDF.
21. **ROH patch scripts** reference files that do not exist in the repo (`optimized_20251216_143739/`, `merged_all_samples.*`).
22. **Empty dirs and files**: `2_Results/optimized_20260114_103126/` is empty. `6_GeneticDiversity/README.md` and `8_FROH_LD_decay/README.md` are 0 bytes.
23. **External paths**: LD `20251215`, ROH `20251215` (merge cells), and `roh_mhmm.ipynb` depend on a separate `bwambae` project tree, not in this repo.

## 9. Test scripts, dead code, scratch artefacts

- `6_GeneticDiversity/1_Scripts/test_*.py` (6 files).
- `calculate_Pi_phase1.py`: `_test` artefacts in output names.
- `6_GeneticDiversity/1_Scripts/temp_pop_files/` (18 sample lists written into the source tree by the vcftools notebook).
- `6_GeneticDiversity/2_Results/figures/test_*_X_results.csv`, `*phase1_test.png`.
- Notebook cells with `exec_count=None` in `20251009` (78, 117, 118, 119). Some are plotting helpers, cell 119 is a zarr conversion attempt.
- Debug blocks in `20251203` (zarr v2/v3 debugging, after the analysis cells) and `20251009` cell 119.
- Commented-out code: `pop_labels` blocks in `common_phase2_ar1.ipynb`; `#callset = zarr.open('../variation/...')` in `20250729`; `#import vcf`, `#import pysam`, `#import anhima` in `calculate_Pi_phase1.py`.
- ROH: `1_Scripts/.debug/` (test outputs and `test_optimization.py`), `test_fix.txt`, `test_corrected_fix.*`, the four patch and validation scripts.
- LD: `2_LD_decay/1_Scripts/.claude/settings.local.json` (config).

## 10. Most recent / most complete, per analysis (by content, no decision)

- **Pi, theta, Tajima D**: `20251009_Diversity_multiallelic_analysis_phase2_AR1.ipynb`. It is the only version covering all three statistics on the full AR1 genome with accessibility and 18 populations. `20251203_..._chrom3_free.ipynb` is newer but covers only the free chromosome 3 arms.
- **Pi vcftools**: `20250904` notebook, `20250922` boxplot notebook, `analyze_pi.py`. No newer version found. 3L and 3R only.
- **Fst**: `fst_analysis_simple.py` is the only Fst script producing non-degenerate output (with block SE). `20260113_vcftools_fst_analysis.sh` is the newest Fst script but its committed output is all zeros and its z-score is a placeholder. The sgkit notebook (`20260105`) is flagged in section 7.
- **Doubleton sharing**: `doubleton_sharing_analysis.py` (2026-01-05). It has the same definition as the notebook minus the diagnostic branches, but reads a different input zarr.
- **ROH / FROH**: `20251216_Get_ROH_FROH_optimized.ipynb` with `get_roh_optimized.py` (v2.0). Its output directory `optimized_run/` holds results, but the patch scripts reference missing files.
- **LD decay**: `20251216_LD_decay_Cameroon.ipynb`. It matches the LD README and uses the same zarr as the all-populations version. `20251215_LD_decay.ipynb` uses a different dataset (external tree) and is not comparable.

## Open items to confirm (not decisions)

- Which population labels and metadata file are authoritative (section 8, items 1-3).
- Whether `calculate_Pi_phase2.py` and `20251203` are meant to be the full AR1 run or only the free arms.
- Provenance of `vcf2npy_filtered` VCFs and of the Fst result files listed in section 3.
- Whether the doubleton coverage threshold is intended as allele counts (section 4).
- Whether the 3R extent should be 37 Mb or 53 Mb per analysis (section 8, item 6).
