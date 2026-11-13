# 04 - Legacy selection analyses inventory

Read-only inventory of the legacy Selection analyses under
`/Users/loic/research/project/Ag1000gCM_PopGen/SNP_analyses/1_Analyses/` (abbreviated `1A/` below).
Inspected 2026-11-13. Dates are file mtimes from `stat`, not the dates written in READMEs.
Notebooks: code cells only. No design decisions are made here.

Population names used in code: `Daiguene`, `Mayos`, `Gado_Badzere` (H12/XP-EHH/DAVID), `Gado_Zembe` (BayPass, Fst, some file names), `gado_zembe` (lowercase in shell loops). See section 8 for the ecology-label conflicts.

---

## 0. Most recent and most likely current

| Analysis | Most recent script (mtime) | Status |
|---|---|---|
| Intra-pop pi, TajD, F | `7_SelectionScans/1_IntraPops/1_Scripts/gscanIntraPop_multidata.py` (2025-12-10) | Results present in `2_Results/` (60 TSV + summary) |
| Intra-pop H12, fixed SNP windows | `gscanIntraPop_multidata_fixed_snps.py`, `run_h12_fixed_snps_all.sh`, `calibrate_h12_window_size.sh` (all 2025-12-12) | H12 TSVs in `2_Results/` have 1000-SNP windows |
| Inter-pop Fst/Dxy/XP-EHH (zarr) | `2_InterPops/1_Scripts/gscan2popStatDesc.py` (2025-12-04), `cameroon_selection_scan.py` (2025-12-09) | Results in `2_InterPops/2_Results/` |
| Inter-pop XP-EHH (scikit-allel) | `compute_xpehh_scikit_allel.py` (2025-12-12), `run_xpehh_scikit_allel_batch.sh` (2025-12-12) | Most recent XP-EHH; 15 result files in `2_Results/scikit_allel/` |
| Inter-pop XP-EHH/RSB (rehh, SHAPEIT) | `2_InterPops/1_Scripts/run_rehh_shapeit_format.R` (2025-12-09) | Input dir missing (see 8) |
| Inter-pop XP-EHH/RSB (rehh, VCF) | `3_Rehh/1_Scripts/run_rehh_all_chromosomes.R` (2025-12-08); `3_Rehh_phased_vcf/1_Scripts/gscan_xpehh_rsb.R` (2025-12-05) | Results in `3_Rehh_phased_vcf/2_Results/`; input VCF dir empty |
| Functional annotation (snpEff, outliers, peaks) | `8_FunctionSelScans/0[1-4]_*.py` (2026-04-27) | Most outputs in `snpeff_results/` dated Apr 21-29, 2026 |
| BayPass | `11_BayPass/1_Scripts/02_run_baypass.sh`, `03_plot_baypass_results.py` (2026-04-27); `01_prepare_baypass_input.py` (2026-04-21) | Results in `2_Results/` (Apr 21-23) |
| DAVID plot | `12_DAVID/1_Scripts/plot_xpehh_david_annotated.py` (2026-05-28) | Most recent file in scope |
| Orthologs | `13_Orthologs/README.md` (2026-05-05) | Manual web tools, no script |

Likely current chain (by mtime and README cross-reference): intra-pop H12 fixed-SNP, scikit-allel XP-EHH, `8_FunctionSelScans` annotation, BayPass 11, DAVID/Orthologs. Older parallel versions (rehh, gscan2popStatDesc Fst/Dxy, `1_IntraPops` 10 kb H12) remain on disk.

---

## 1. `7_SelectionScans/1_IntraPops` (intra-population)

Statistics: pi, Tajima's D (TajD), inbreeding F, H12 (Garud). Populations: Daiguene (86), Gado_Badzere (95), Mayos (69 per README).

### 1.1 Scripts

| File | Date | Role | Notes |
|---|---|---|---|
| `gscanIntraPop.py` | 2025-12-05 | Legacy single-file scan | zarr (`-z`), `--keep`, `--bed`, `--access` (h5), windows via `allel.windowed_*`. Computes pi, theta_W, TajD, F, Garud H (`windowed_statistic`), default `-w 20000`. Not the multidata path. |
| `gscanIntraPop_multidata.py` | 2025-12-10 | Main script | `--chrom --pop --statistic {pi,tajd,tajima_d,f,inbreeding,h12,garud} --data_dir --output --window_size (10000) --step_size (5000) [--bed_file]`. Selects zarr by statistic (below). `random.seed(42)`, `np.random.seed(42)`. Imports scikit-allel, zarr, h5py, matplotlib, seaborn (plotting imports unused in analysis). |
| `gscanIntraPop_multidata_fixed_snps.py` | 2025-12-12 | Variant with H12 in fixed SNP windows | Adds `--snps_per_window` (argparse default 1000; function default 500). Non-H12 stats keep bp windows. Windows with <10 SNPs give `[0,0,0,0]`. Same seeds. |
| `run_intrapop_multidata.sh` | 2025-12-07 | Driver | `CHROMOSOMES=(2L 2R 3L 3R X)`, `POPULATIONS=(Daiguene Mayos Gado_Badzere)`, `STATISTICS=(pi tajd f h12)`, window 10000/5000 hard-coded. Calls `create_zarr_datasets.py`. Absolute `/Users/loic/...` paths. |
| `run_analysis.sh` | 2025-12-07 | Wrapper | Subcommands `test`, `create_zarr [chroms]`, `run_stat <chrom> <pop> <stat>`. Window 10000/5000. |
| `run_intrapop_analysis.sh` | 2025-12-04 | Driver for legacy `gscanIntraPop.py` | Uses `CMgam_chrom${chrom}_biallelic.zarr`, `--keep ../2_Results/${pop}_samples.txt`, `--bed ../2_Results/${chrom}.bed`, `--access .../accessibility.h5`, windows 10000/5000. Outputs `../2_Results/${pop}_${chrom}*`. No matching outputs found in `2_Results/`. |
| `run_h12_fixed_snps_all.sh` | 2025-12-12 | H12 driver (fixed SNP) | `SNPS_PER_WINDOW=1000`, `STATISTIC=h12`, pops `gado_zembe daiguene mayos` (file labels) and `Gado_Badzere Daiguene Mayos` (zarr names), `DATA_DIR=0_Data`, output `2_Results`. |
| `calibrate_h12_window_size.sh` | 2025-12-12 | H12 window calibration | `WINDOW_SIZES=(100 500 1000 1500)` SNPs. Criterion: smallest window with mean H1 < 0.01. Output `2_Results/h12_calibration/h12_window_calibration_results.txt`. Tail of that file recommends 500 SNPs for the Mayos block shown. Full recommendation per pop not checked. |
| `create_zarr_datasets.py` | 2025-12-10 | Builds zarr inputs | (a) `CMgam_{chrom}_multiallelic_nofilter.zarr` copied from `AG1K_chrom{chrom}_multiallelic*.zarr`; (b) `CMgam_{chrom}_{pop}_biallelic_maf01.zarr` converted from `vcf/biallelic/CMgam/ag1000g.phase2.ar1.pass.biallelic.CMgam.{chrom}.{pop}.maf.vcf.gz`; (c) phased zarr block commented out. |
| `regenerate_population_zarr.py` | 2025-12-09 | Builds population haplotype zarr | Reads consolidated main Sanger haplotype zarr, selects samples by `ox_code` from sample metadata, writes `ag1000g.phase2.ar1.haplotypes.{chrom}.{pop}.zarr`. |
| `create_sample_files.py` | 2025-12-04 | Writes `*_samples.txt` from metadata | Looks for alternative metadata files. |
| Plot and test scripts (`plot_intrapop_genome_scan.py`, `plot_sfs_ld_genome_scan.py`, `test_*.py`), `old/` | not checked | - | - |

Notebooks (code cells read):
- `Haplotype_data_preparation.ipynb`: FTP download of Sanger phase2 AR1 haplotype zarr (`ftp://ngs.sanger.ac.uk/production/ag1000g/phase2/AR1/haplotypes/main/zarr/`) to `0_Data/haplotypes/zarr/`. Provenance of the phased zarr used by H12, scikit XP-EHH and rehh-zarr paths.
- `common_phase2_ar1.ipynb`: imports, `np.random.seed(42)`. `imports.ipynb` (and the `old/` copy): boilerplate only.

### 1.2 Tools

- pi `allel.sequence_diversity`; TajD `allel.tajima_d`; F `allel.inbreeding_coefficient` (nanmean per window; `max_allele()==1`, `is_segregating()`); H12 `allel.garud_h` (h1, h12, h123, h1_2).
- Legacy `gscanIntraPop.py` also uses `windowed_watterson_theta` and an accessibility mask.
- scikit-allel 1.3.13 (2_InterPops README); numpy pinned to 1.26.4 per IntraPops summary log. No requirements file found.

### 1.3 Inputs (as coded)

| Stat | Input | Filter | Phased? |
|---|---|---|---|
| pi, TajD | `0_Data/zarr/AG1K_chrom{chrom}_multiallelic.acc.zarr` (or `_acc.zarr`, or `AG1K_chromX_...`) | none | no |
| F | `0_Data/zarr/CMgam_{chrom}_{pop}_biallelic_maf01.zarr` | MAF >= 0.01 | no |
| H12 | `0_Data/haplotypes/zarr/ag1000g.phase2.ar1.haplotypes.{chrom}.{pop}.zarr` | MAF >= 0.01 (README) | yes |

Sample files: `1_IntraPops/1_Scripts/{Daiguene,Mayos,Gado_Badzere}_samples.txt` (`wc -l` = 86, 68, 95). README says Mayos 69, a changelog says 70.

### 1.4 Parameters

- Windows: bp 10 000, step 5 000 (pi, TajD, F; all wrappers). H12: multidata uses bp windows from the same grid; fixed_snps uses SNP windows (`--snps_per_window`, 1000 in the driver).
- Chromosomes: 2L 2R 3L 3R X.
- Seeds: `random.seed(42)`, `np.random.seed(42)` in both multidata scripts and `gscanIntraPop.py`. No stochastic step found in these analyses.

### 1.5 Outputs

- `1_IntraPops/2_Results/{pi,tajd,f,h12}_{pop}_{chrom}.tsv`: 4 stats x 3 pops x 5 chroms = 60 files. Columns: `chrom start end snp_count` + stat (`h1 h12 h123 h1_2` for H12).
- Observed H12 headers: `chrom start end snp_count h1 h12 h123 h1_2`. Observed H12 rows: `snp_count = 1000`, windows span ~0.7 Mb (fixed-SNP), not 10 kb.
- `analysis_summary.txt` (2025-12-10), `intrapop_genome_scan_combined.{png,pdf}`, `test_intrapop_visualization.png`, `figures/`, `h12_calibration/`.
- Legacy `gscanIntraPop.py` outputs (`*_{chrom}` names) not present in `2_Results/`.

---

## 2. `7_SelectionScans/2_InterPops` (inter-population)

Statistics: Fst (Weir-Cockerham), Dxy, XP-EHH, RSB. Pairs: Daiguene vs Mayos, Daiguene vs Gado_Zembe, Mayos vs Gado_Zembe.

### 2.1 Scripts (`2_InterPops/1_Scripts/`)

| File | Date | Role | Notes |
|---|---|---|---|
| `gscan2popStatDesc.py` | 2025-12-04 | Fst, Dxy, XP-EHH from zarr | `-z zarr`, `--pop1/--pop2` (sample files), `-b bed`, `-w` (default 1000 SNPs), `-s` step, `--maf` (CLI default 0.00), `--access` optional. Fst: `allel.moving_weir_cockerham_fst(size=windows, step, max_allele=1)`. Dxy: in-house per-window loop. Filter: `is_segregating & max_allele==1 & maf > cutoff`. Seeds 42. |
| `cameroon_selection_scan.py` | 2025-12-09 | Batch driver (zarr path) | Runs `gscan2popStatDesc.py` for 3 pairs x 5 chroms with `--maf 0.01 --windows 1000 --step 500 --access`. Input `0_Data/zarr/CMgam_chrom{chrom}_biallelic.zarr`. Output `2_InterPops/2_Results/`. Docstring says "chromosomes 3L and 3R" but loop covers all five. |
| `run_fst_dxy_analysis.sh` | 2025-12-09 | Alternative driver | `MAF=0.01`, `WINDOW_SIZE=1000`, `STEP_SIZE=500`, pops `Gado_Badzere Mayos Daiguene`. Finds zarr with globs `${DATA_DIR}/zarr/*${chrom}*${pop}*.zarr`, takes the first match. Expects `*_fst_dxy.FST.DXY.txt` (not produced by `gscan2popStatDesc.py`). |
| `compute_xpehh_scikit_allel.py` | 2025-12-12 | XP-EHH + Hudson Fst (scikit-allel) | Inputs `0_Data/haplotypes/zarr/ag1000g.phase2.ar1.haplotypes.{chrom}.{pop}.zarr` (`calldata/GT`). `--min_maf 0.05`, `--min_ehh 0.05`. `allel.xpehh(include_edges=True)`, `allel.standardize`, `allel.hudson_fst`. Own HDF5 cache `cache_hdf5` (gzip) because `allel.util.hdf5_cache` "may not work". Plot `RdBu`, vmin -7, vmax 7. `--create_combined` for 3-panel figure. Pops limited by argparse `choices`. |
| `run_xpehh_scikit_allel_batch.sh` | 2025-12-12 | Batch driver | `POPULATIONS=(Gado_Badzere Daiguene Mayos)`, all i<j pairs, all 5 chroms, `--min_maf 0.05 --min_ehh 0.05`. Skips a pair/chrom if haplotype zarr missing. Final combined figure: Gado_Badzere vs Daiguene, chrom X. |
| `run_rehh_shapeit_format.R` | 2025-12-09 | rehh XP-EHH/RSB, SHAPEIT | Inputs `0_Data/haplotypes/shapeit/population_haps/{pop}.{chrom}.haps` + `.sample`. `data2haplohh(allele_coding="none", min_perc_geno.hap=50, min_perc_geno.mrk=90, min_maf=0.01)`. `scan_hh(phased=TRUE, polarized=FALSE)` (no maxgap). `ines2rsb`, `ies2xpehh`. Windows `slideFunct(…,1000,1000)`. Output `2_Results/rehh_haps/{chr}_{p1}_vs_{p2}_shapeit.{xpehh,windows}.txt` (30 files present). |
| `run_rehh_all_populations.sh` | 2025-12-09 | Driver for the R script above | `--test` (X only) / `--full`. |
| `gscan_xpehh_rsb.R` | (not checked) | Legacy rehh, VCF argv | README command block: `vcftools --keep k1 --non-ref-ac 1 --max-alleles 2`; sample lists from `wilding.samples.meta.txt` (another project's name). |
| `extract_pop_from_haps_optimized.R/.sh` | not checked | Writes population SHAPEIT `.haps`/`.sample` to `shapeit/population_haps/` (15 files expected). Dir absent. |
| `diploshic.cmd.txt` | 2025-12 | Discoal command list | Training-data simulations for diploSHIC (40 haplotypes, 1000 reps, 110 kb, Libreville demography). No run script found. |
| Plot scripts, `test_plot_rehh.py` | not checked | Plots / tests | - |
| `deprecated/20251204_Generate_biallelic_filtered_data_selection_scan.ipynb` | 2025-12-04 | Notebook (code cells) | `allel.vcf_to_zarr` from `0_Data/vcf/biallelic/CMgam/ag1000g.phase2.ar1.pass.biallelic.CMgam.acc.{chrom}.vcf.gz` into `0_Data/zarr/CMgam_chrom{c}_biallelic.zarr` for 2L, 2R, 3L, 3R, X. This is the origin of the `CMgam_chrom*_biallelic.zarr` inputs. Note `.acc.` file pattern, not `.maf.`. |
| `old/20160708 selection exploration.ipynb` | 2016-07 | Notebook (code cells), legacy | Phase1-era. `@allel.util.hdf5_cache` on `/data/coluzzi/...` paths. `compute_xpehh`: `allel.stats.xpehh(min_ehh, include_edges=True)`, `standardize`, `hudson_fst` (negatives clipped to 0), iHS also computed. README says the scikit-allel script was adapted from this notebook. `np` seed not checked. |

### 2.2 Tools

- Fst: `allel.moving_weir_cockerham_fst` (gscan2popStatDesc) and `allel.hudson_fst` (scikit XP-EHH script).
- Dxy: in-house in `gscan2popStatDesc.py`.
- XP-EHH: `allel.xpehh` (scikit-allel, tested 1.3.13) and `rehh` (R, `scan_hh`, `ies2xpehh`, `ines2rsb`).
- RSB: `rehh::ines2rsb`.
- **vcftools**: not used for Fst/Dxy in any current script. It appears only in the legacy README command block to subset VCFs before rehh.
- **snpEff**: only in `8_FunctionSelScans` (see section 4).
- **diploSHIC**: only the discoal command list (`diploshic.cmd.txt`). No run or training script.
- **BayPass**: section 5.

### 2.3 Inputs

- zarr: `0_Data/zarr/CMgam_chrom{c}_biallelic.zarr` (cameroon driver, `run_fst_dxy`). **Not present** in `0_Data/zarr/` at inspection; `0_Data/zarr/` holds only phase1/phase2 zip archives. `zarr_v3/biallelic/CMgam/` has only 3L and 3R.
- haplotype zarr: `0_Data/haplotypes/zarr/ag1000g.phase2.ar1.haplotypes.{chrom}.{pop}.zarr` for 2L, 2R, 3L, 3R, X x 3 pops (present; 28 entries incl. calldata zips).
- SHAPEIT: `0_Data/haplotypes/shapeit/` has only `ag1000g.phase2.ar1.haplotypes.{chr}.gz` and `samples.{chr}.gz`. `population_haps/` **absent**.
- Sample files: `Daiguene_samples.txt` (86), `Mayos_samples.txt` (68 lines), `Gado_Badzere_samples.txt` (95) in `2_InterPops/1_Scripts/`.
- BED: `2_InterPops/2_Results/{chrom}.bed`.

### 2.4 Parameters

| Analysis | MAF | Windows | Step | min_ehh | Other |
|---|---|---|---|---|---|
| gscan2popStatDesc (cameroon driver) | 0.01 | 1000 SNPs | 500 | - | access file |
| run_fst_dxy_analysis.sh | 0.01 | 1000 SNPs | 500 | - | - |
| compute_xpehh_scikit_allel.py | 0.05 (CLI default and batch) | per SNP | - | 0.05 | include_edges=True |
| run_rehh_shapeit_format.R | 0.01 | slideFunct 1000/1000 | - | - | min_perc_geno 50/90 |
| run_rehh_all_chromosomes.R | not set (VCF `allele_coding="01"`) | slideFunct 1000/1000 | - | - | phased=TRUE |

Note: MAF differs between scikit XP-EHH (0.05) and rehh/gscan (0.01). No version noted.

### 2.5 Outputs

- `2_Results/{chr}_{p1}_vs_{p2}.fst_dxy.scan.txt`: columns `chrom start stop count fst dxy xpehh_mean st_xpehh_w_median st_xpehh_w_std xpehh_max xpehh_min`. 15 files (3 pairs x 5 chroms) present, not 24 as README says.
- `2_Results/{chr}_{p1}_vs_{p2}.xpehh.txt` (gscan): `chrom pos xpehh`, many NaN. Top-level has 15 files plus `test_2L_*`, `test_3L_*`.
- `2_Results/scikit_allel/{chr}_{p1}_vs_{p2}_scikit_allel.xpehh.txt`: 15 files. Header `chrom pos rsb pval_rsb xpehh pval_xpehh fst` (rsb and pval columns empty). Plus `_scikit_allel_xpehh.png`, `combined_xpehh_scikit_allel.png`, `cache/`.
- `2_Results/rehh_haps/` (30 files, `_shapeit.{xpehh,windows}.txt`); `rehh_phased_vcf/` and `scikit_allel_old/` not checked.

---

## 3. `7_SelectionScans/3_Rehh` and `3_Rehh_phased_vcf` (rehh, phased VCF)

Two parallel folders with overlapping scripts. The README in `3_Rehh_phased_vcf` describes SHAPEIT input and lists `run_rehh_shapeit_format.R`, which is not in that folder.

### 3.1 `3_Rehh/1_Scripts/`

- `run_rehh_all_chromosomes.R` (2025-12-08): inputs `0_Data/vcf/phased/…CMgam.{chrom}.{pop}.maf.phased.vcf.gz`; `data2haplohh(vcfR, allele_coding="01")`, `scan_hh(phased=TRUE, polarized=FALSE)`, `ines2rsb`/`ies2xpehh`, `slideFunct(…,1000,1000)`. Output `2_Results/{chrom}_{p1}_vs_{p2}.{xpehh,windows}.txt`. Wrapper `run_rehh_analysis.sh` has hard-coded `/Users/loic/...` paths.
- `2_Results/` has 14 `*.windows.txt` and a log. **No per-SNP `.xpehh.txt`.**

### 3.2 `3_Rehh_phased_vcf/1_Scripts/`

- `gscan_xpehh_rsb.R` (2025-12-05): argv `vcf1 vcf2 pop1 pop2 out`; writes `{out}_bySNP.txt`, `_byWindows.txt`, `_summaryStat.txt`. Also contains `run_rehh_all_chromosomes.R` and `plot_rehh_results.py`.
- `2_Results/`: 2L–X `{chr}_{p1}_vs_{p2}.xpehh.txt` (up to ~114 MB) and `.windows.txt`, `rehh_manhattan_plots.{png,pdf}`.
- `min_maf` not set in the VCF path; `maxgap=5000` is commented out (rehh default used).

---

## 4. `8_FunctionSelScans` (annotation of selection signals)

Scripts (all dated 2026-04-27, README 2026-04-23):

| File | Role | Inputs | Outputs |
|---|---|---|---|
| `01_extract_selection_outliers.py` | Empirical p-values and top-1% outliers | `1A/7_SelectionScans/1_IntraPops/2_Results/h12_{pop}_{chrom}.tsv`; `2_InterPops/2_Results/scikit_allel/*.xpehh.txt` | `snpeff_results/h12_outliers_{all_pops,Daiguene,Gado_Badzere,Mayos}.bed`; `xpehh_outliers_*.bed` |
| `02_parse_snpeff_closest.py` | Parses `snpEff closest` output and annotates outlier windows/SNPs with gene and signed XP-EHH | same + `*.closest.bed` | `h12_gene_annotations.tsv`, `h12_gene_summary.tsv`, `xpehh_gene_annotations.tsv`, `xpehh_gene_summary.tsv`, `genes_h12_xpehh.tsv`, `selection_annotation_report.txt` (names from listing; code not read in full) |
| `03_baypass_snpeff.py` | BayPass XtXst and \|C2\| outliers, snpEff closest, 3-way intersection | `11_BayPass/2_Results/{chrom}_positions.txt`, `{chrom}_baypass_summary_pi_xtx.out`, `{chrom}_baypass_summary_contrast.out` | `baypass_*` BEDs and tables, `baypass_only_regions.tsv`, `genes_tri_method.tsv` (**none present** in `snpeff_results/`) |
| `04_xpehh_peak_annotation.py` | Peaks of \|XP-EHH\| (200 kb minimum spacing) and nearest gene | `2_InterPops/2_Results/scikit_allel/{chrom}_{comp}_scikit_allel.xpehh.txt`; `snpeff_results/xpehh_gene_annotations.tsv` | `xpehh_peaks_{comp}.tsv`, `xpehh_peaks_all.tsv` (present) |

Thresholds (code): `PERCENTILE = 99` everywhere.
- H12: empirical right-tail p-value (rank-based) pooled over all windows and pops; keep p <= 1st percentile.
- XP-EHH: `2*norm.sf(|x|)` pooled over all comparisons; keep the 1% smallest p (01/02). 04 instead uses the 99th percentile of \|xpehh\| pooled over comparisons.
- BayPass: 99th percentile of XtXst; 99th percentile of \|C2\| over all three contrasts.
- README gives numeric cut-offs (H12 >= 0.067, |XP-EHH| >= 3.74, XtXst >= 23.76, |C2| >= 11.07). Not reconciled with code output in this inventory.

snpEff:
- `snpeff_db/snpEff.config`: `data.dir = ./data/`, genome `AgamP4`, chromosomes 2L 2R 3L 3R X.
- `snpeff_db/data/AgamP4/`: `genes.gff`, `sequences.fa`, `sequence.*.bin`, `snpEffectPredictor.bin`.
- `snpeff_db/build.log`: SnpEff 5.4c (build 2026-02-23).
- README build command: `snpEff build -gff3 -noCheckCds -noCheckProtein -v AgamP4` using `Anopheles_gambiae.AgamP4.62.gff3`. Data dir holds `genes.gff` (not `.gff3`). Not reconciled.
- Invocation: `03_baypass_snpeff.py` runs `conda run snpEff closest -config snpEff.config -dataDir ./data AgamP4` via subprocess. Closest files for H12 and XP-EHH were produced earlier (2026-04-21, before the scripts' Apr 27 edits). `h12_snpeff.log` and `xpehh_snpeff.log` are 0 bytes.

Other outputs in `snpeff_results/`: `gene_annotations_gff3.tsv`, `coding_vs_noncoding_proportions.txt`, `david_*` lists (section 6), `david_xpehh_peaks_gene_summary.tsv`.

---

## 5. `11_BayPass` (BayPass 3.1)

### 5.1 Scripts

| File | Date | Role |
|---|---|---|
| `01_prepare_baypass_input.py` | 2026-04-21 | For each chrom, reads `bcftools query -f '%CHROM\t%POS\t%AC\t%AN\n'` on `0_Data/vcf/biallelic/CMgam/ag1000g.phase2.ar1.pass.biallelic.CMgam.{chrom}.{pop}.maf.vcf.gz` for pops `Daiguene, Gado_Zembe, Mayos`. Intersects positions. Writes `{chrom}_positions.txt` and `{chrom}_baypass.geno` (one line per SNP, `n_ref n_alt` per pop). |
| `02_run_baypass.sh` | 2026-04-27 | Runs `g_baypass` for each chrom. Core model with XtX, Omega, and contrasts (single run). |
| `03_plot_baypass_results.py` | 2026-04-27 | Figures: XtXst genome scan and 3-panel C2 scan. Reads `{chrom}_baypass_summary_pi_xtx.out`, `{chrom}_baypass_summary_contrast.out`, `snpeff_results/baypass_only_regions.tsv` (falls back to hard-coded regions). |
| `contrasts.txt` | 2026-04-21 | 3x3 contrast matrix (see 5.3). |

### 5.2 Parameters (`02_run_baypass.sh`)

- Executable `/Users/loic/baypass_public-master/sources/g_baypass` (BayPass 3.1 per README).
- `-nval 1000 -thin 20 -burnin 5000 -npilot 20 -pilotlength 500 -nthreads 16 -seed 42`.
- Log headers confirm: 20 pilot runs x 500; burn-in 5000; 1000 samples every 20 iterations.
- Log warning: `*igets* variable cmd_rho undefined`.
- No `-omegafile` option in `02` (README step 2b assumes one).

### 5.3 Contrasts (as in `contrasts.txt`, column order Daiguene, Gado_Zembe, Mayos)

```
-1  0 +1   -> contrast 1: Mayos (+) vs Daiguene (-)
 0 -1 +1   -> contrast 2: Mayos (+) vs Gado_Zembe (-)
+1 -1  0   -> contrast 3: Daiguene (+) vs Gado_Zembe (-)
```

The label mapping in `03_plot_baypass_results.py` matches this file. Other documents number contrasts differently (section 8).

### 5.4 Inputs present or missing

- Per-pop maf VCFs `…CMgam.{chrom}.{pop}.maf.vcf.gz`: **not present** in `0_Data/vcf/biallelic/CMgam/` at inspection. That folder has only `…CMgam.3L.vcf.gz`, `…CMgam.3R.vcf.gz` (+ indexes).
- `2_Results/` already contains `{chrom}_baypass.geno` (2L 20 MB, 2R 31 MB, 3L 18 MB, 3R 25 MB, X 6.7 MB), `_positions.txt`, `_baypass_summary_{pi_xtx,contrast,pij,beta_params,lda_omega}.out`, `_mat_omega.out`, logs (Apr 21-23, 2026). The `.pij` summaries are 0.1-0.56 GB each.
- `NOTE_TECHNIQUE_2La_inversion_contraste_C2.md` (2026-04-27): checks population labels for the C2 figure (concludes labels are correct) and explains the absence of C2 signal in Gado_Zembe vs Mayos by the 2La inversion dominating Omega.

### 5.5 Outputs

- `2_Results/{chrom}_baypass_summary_pi_xtx.out` (cols: `MRK M_P SD_P M_XtX SD_XtX XtXst log10(1/pval)`).
- `2_Results/{chrom}_baypass_summary_contrast.out` (cols: `CONTRAST MRK C2 log10(1/pval)`).
- Figures in `2_Results/figures/` (not inspected).

---

## 6. Gene-list interfaces to 12_DAVID and 13_Orthologs (interface only)

Both stages are manual (web tools). No script in the repo writes the `david_*_gene_list.txt` files. The only producers referenced are the 12 and 13 READMEs and the 12 plot script.

### 6.1 Gene lists (`8_FunctionSelScans/snpeff_results/`)

| File | Lines | Format | Used by |
|---|---|---|---|
| `david_background_all_genes.txt` | 13 107 | AGAP IDs, one per line, no header | DAVID background (AgamP4.62) |
| `david_Gado_Badzere_vs_Mayos_gene_list.txt` | 638 | AGAP IDs, no header | DAVID (12_DAVID README) |
| `david_Gado_Badzere_vs_Daiguene_gene_list.txt` | 668 | AGAP IDs | 13 (Orthologs README counts) |
| `david_Daiguene_vs_Mayos_gene_list.txt` | 737 | AGAP IDs | none documented |
| `david_Gado_Badzere_vs_Mayos_Dmel_gene_list.txt` | 484 | FBgn IDs (D. melanogaster) | none documented |
| `david_xpehh_peaks_gene_list.txt` | 1 310 | AGAP IDs (union of 3 comparisons) | 13 (DIOPT and BioMart input) |

Line counts from `wc -l`; a missing trailing newline would change the count by one.

### 6.2 `12_DAVID`

- Input: `david_Gado_Badzere_vs_Mayos_gene_list.txt` (ENSEMBL_GENE_ID), background `david_background_all_genes.txt`, *An. gambiae*.
- Output (manual download): `12_DAVID/2_DAVID_Results/Functional_Annotations/{Chart_report,Clustering_report}/*.csv` (2026-05-04). Summaries in `12_DAVID/3_Results/*.md` and `figures/combined_xpehh_david_annotated.png`.
- Script `1_Scripts/plot_xpehh_david_annotated.py` (2026-05-28) reads XP-EHH files from `--results_dir` (globs `*_scikit_allel.xpehh.txt`, then `*.xpehh.txt`). Paths hard-coded under `/Users/loic/...`.

### 6.3 `13_Orthologs`

- Input: `david_xpehh_peaks_gene_list.txt` (1 310 AGAP IDs), pasted into DIOPT and the Ensembl Metazoa BioMart AgamP4 gene-ID filter.
- DIOPT output `1_DIOPT/diopt_results_2026-05-04 103040.csv`: key columns `Search Term`, `Fly Species Gene ID`, `Fly Symbol`, `DIOPT Score` (0-11), `Rank`. README suggests `Rank == "high"` or score >= 8.
- BioMart output `2_Ensembl_biomart/mart_export-2.txt`: one row per transcript; key columns `Gene stable ID`, `D. melanogaster gene stable ID`. Deduplicate on gene ID before joining.
- Joins to peak tables are manual; no join script found.

---

## 7. Parameters and inputs cross-check (what is missing on disk)

| Expected input | Path used by code | Status (2026-11-13) |
|---|---|---|
| Phased haplotype zarr | `0_Data/haplotypes/zarr/ag1000g.phase2.ar1.haplotypes.{chrom}.{pop}.zarr` | present, 2L/2R/3L/3R/X x 3 pops |
| Population haplotype zarr from regenerate script | same | same |
| Biallelic CMgam zarr | `0_Data/zarr/CMgam_chrom{c}_biallelic.zarr`, `CMgam_{c}_{pop}_biallelic_maf01.zarr` | **absent** (0_Data/zarr has phase1/2 zips only) |
| Multiallelic AG1K zarr (pi, TajD) | `0_Data/zarr/AG1K_chrom*_multiallelic*.zarr` | **absent** |
| SHAPEIT population haps | `0_Data/haplotypes/shapeit/population_haps/` | **absent** (only `.gz` per chrom) |
| Phased VCF (rehh) | `0_Data/vcf/phased/*.maf.phased.vcf.gz` | dir **empty** |
| Biallelic maf VCF (BayPass, zarr create) | `0_Data/vcf/biallelic/CMgam/*.{chrom}.{pop}.maf.vcf.gz` | **absent** (only 3L and 3R biallelic VCFs) |
| zarr_v3 biallelic | `0_Data/zarr_v3/biallelic/CMgam/` | 3L and 3R only |

---

## 8. Contradictions and duplicates

1. **Ecology labels for populations (4 versions):**
   - `7_SelectionScans/README.md`: Daiguene forest, Gado_Badzere savanna, Mayos transition.
   - `2_InterPops/1_Scripts/README`: Gado_Badzere forest, Mayos savannah, Daiguene intermediate.
   - `11_BayPass/README.md`: Mayos forest (4.34 N), Daiguene intermediate (4.78 N), Gado_Zembe savanna/arid (5.75 N).
   - `8_FunctionSelScans/README.md` contrast table: Daiguene vs Gado_Zembe = "Forêt vs Transition"; Daiguene vs Mayos = "Forêt vs Savane".
   - `13_Orthologs/README.md`: Gado vs Mayos = "aride vs forêt"; Gado vs Daiguene = "aride vs savane". `12_DAVID/README.md`: Gado_Badzere vs Mayos = "forêt vs savane".
2. **BayPass contrast numbering:**
   - `contrasts.txt` and `11_BayPass/README.md`: 1 = Mayos vs Daiguene, 2 = Mayos vs Gado_Zembe, 3 = Daiguene vs Gado_Zembe.
   - `8_FunctionSelScans/README.md`: 1 = Daiguene vs Gado_Zembe, 2 = Daiguene vs Mayos, 3 = Gado vs Mayos.
   - `03_plot_baypass_results.py` header comment: row 1 `[1 -1 0]` = Daiguene vs Gado_Zembe; row 2 `[1 0 -1]` = Daiguene vs Mayos; row 3 `[0 1 -1]` = Gado vs Mayos. These rows do not match `contrasts.txt` (row 2 is `[0 -1 +1]`). The plot code's label map follows `contrasts.txt`.
   - `02_run_baypass.sh` echo: "Mayos vs Daiguene [-1 0 +1]", "Mayos vs Gado_Zembe [0 -1 +1]", "Daiguene vs Gado_Zembe [+1 -1 0]" (matches `contrasts.txt`).
3. **Population name variants:** Gado_Badzere (H12, XP-EHH, DAVID, scikit), Gado_Zembe (BayPass, Fst file names, `3_Rehh` result names, `contrasts.txt`), gado_zembe (lowercase shell loops in `run_h12_fixed_snps_all.sh` and `calibrate_h12_window_size.sh`), Gado-Zembe / Gado-Badzéré in prose. Same population.
4. **Sample counts:** Mayos 69 (README), 70 (IntraPops changelog), 68 lines (`Mayos_samples.txt`, both folders). Daiguene 86 and Gado 95 match everywhere.
5. **H12 window definition:** `1_IntraPops/README.md` and `run_analysis.sh` say 10 kb bp windows. Observed `2_Results/h12_*.tsv` have `snp_count = 1000` (fixed SNP). `calibrate_h12_window_size.sh` recommends 500 SNPs. `gscanIntraPop_multidata_fixed_snps.py` argparse default 1000, function default 500. `gscanIntraPop_multidata.py` H12 uses bp windows. `8_FunctionSelScans/README.md` describes 1000-SNP windows.
6. **H12 phased input:** `multidata_README` and `run_intrapop_multidata.sh` expect `CMgam_{chrom}_{pop}_biallelic_maf01_phased.zarr`. `gscanIntraPop_multidata.py` reads `haplotypes/zarr/ag1000g.phase2.ar1.haplotypes.{chrom}.{pop}.zarr`. `run_intrapop_multidata.log` shows a phased-VCF to zarr conversion. The phased block in `create_zarr_datasets.py` is commented out.
7. **Pi/TajD input:** `1_IntraPops/README.md` says "biallelic nofilter"; code reads AG1K multiallelic zarr. `create_zarr_datasets.py` writes `CMgam_{chrom}_multiallelic_nofilter.zarr` (name says multiallelic). The `1_IntraPops` README also says pi is multiallelic. Multiallelic/biallelic wording conflicts.
8. **XP-EHH MAF:** 0.05 (scikit batch) vs 0.01 (rehh, gscan, cameroon driver). Not reconciled.
9. **Fst output naming:** `run_fst_dxy_analysis.sh` expects `*_fst_dxy.FST.DXY.txt`; `gscan2popStatDesc.py` and results use `*.fst_dxy.scan.txt`. No `FST.DXY` file present.
10. **Fst file count:** `2_InterPops/1_Scripts/README` says 24 Fst/Dxy files expected; 15 present.
11. **`cameroon_selection_scan.py`:** docstring says chromosomes 3L and 3R; loop covers all five.
12. **3_Rehh_phased_vcf README:** describes SHAPEIT `.haps` input and `run_rehh_shapeit_format.R`; the folder has VCF-based scripts and the SHAPEIT script lives in `2_InterPops`. `3_Rehh/2_Results` has windows only, though `run_rehh_all_chromosomes.R` writes both.
14. **Duplicate rehh pipelines:** `3_Rehh` and `3_Rehh_phased_vcf` (same `run_rehh_all_chromosomes.R`); `2_InterPops` has a SHAPEIT rehh variant. Outputs in `rehh_haps` and `rehh_phased_vcf` are separate.
15. **Duplicate XP-EHH:** zarr-based `gscan2popStatDesc.py`, scikit `compute_xpehh_scikit_allel.py` (`scikit_allel/`, plus `scikit_allel_old/`), and rehh. Scripts 01 and 04 read `scikit_allel/` only.
16. **Duplicate intra-pop drivers:** `run_intrapop_multidata.sh`, `run_analysis.sh`, `run_intrapop_analysis.sh` (legacy), `run_h12_fixed_snps_all.sh`; output names overlap (`h12_{pop}_{chrom}.tsv`).
17. **Duplicate plot scripts:** intra and inter genome-scan plots, `plot_rehh_results.py` (x3), `plot_xpehh_combined_figure.py`, `plot_xpehh_david_annotated.py`. Not compared.
18. **BayPass Omega reuse:** README step 2b reuses Omega; `02_run_baypass.sh` has no omega-input flag.
19. **snpEff GFF name:** README `Anopheles_gambiae.AgamP4.62.gff3`; data dir has `genes.gff`.
20. **BayPass thresholds:** README values (XtXst >= 23.76, |C2| >= 11.07) vs p99 computed in `03_baypass_snpeff.py` (value not checked).
21. **Gene list sizes:** Daiguene vs Mayos list 737 lines and Gado vs Daiguene 668, against the 13 README "~468/668 (Daiguene)" Dmel-link count.
22. **Mtime ordering:** `snpeff_results/*.closest.bed` (Apr 21) predate the Apr 27 scripts that consume them.

---

## 9. Seeds

- `random.seed(42)` / `np.random.seed(42)`: the three intra-pop gscan scripts, `gscan2popStatDesc.py`, `common_phase2_ar1.ipynb`. BayPass: `-seed 42`.
- None in scikit XP-EHH, rehh, FunctionSelScans 01-04, `cameroon_selection_scan.py`, `run_fst_dxy_analysis.sh`. No stochastic step found in the intra-pop statistics.

## 10. Not inspected

`docs/` (headers only), `renv`, `old/` and `deprecated/` beyond notebook code cells, plot and test scripts, `extract_pop_from_haps_optimized.*`, `scikit_allel_old/`, `rehh_phased_vcf/`, DAVID GO/Pathways, `snpeff_results/*.tsv` contents, `0_Data/GONE/`. No computation was run.
