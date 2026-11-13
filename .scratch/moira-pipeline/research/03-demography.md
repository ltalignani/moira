# Legacy Demography inventory (ticket 03)

Read-only inventory of `/Users/loic/research/project/Ag1000gCM_PopGen/SNP_analyses/`:
`1_Analyses/9_Demography`, `1_Analyses/5_DADI_Panmixia_test`, `0_Data/GONE`.
Notebooks were read as code cells only. Mtimes are from `ls`/`stat`. Nothing was modified.
Items marked **(inferred)** are not confirmed by code in this repo.

## 0. Most recent version and status

- Most recently modified GONE analysis notebook: `9_Demography/1_Scripts/20250901_GONE_analysis_chrom3_free_regions_all_pops.ipynb` (mtime 2025-11-20). Its outputs in `2_Results/chrom3_24cM/` are dated 2025-09-01, so the notebook was edited after its outputs were written.
- GONE artwork: `20250901GONE_artwork_all_pops.ipynb` (2025-10-16). Figures are dated 2025-09-08.
- GONE prep: `20250827_Gone.ipynb` (2025-09-29, bash kernel).
- Most recent DADI result: `panmixia_test_results_summary.csv` from `panmixia_test_cameroon_pairwise.py` (pipeline run finished 2026-09-11 11:19, exit 0, per `2_Results/panmixia_pipeline_run.log`).
- Superseded/duplicate: `9_Demography/1_Scripts/common.ipynb` (helper, run via `%run` from the artwork notebook). `panmixia_test_daiguene_mayos_only.py` is a single-pair variant; see Section 3.

## 1. 9_Demography (GONE, GONE1-style pipeline)

### 1.1 Scripts

| File | Kernel | Role |
|---|---|---|
| `1_Scripts/20250827_Gone.ipynb` | bash | VCF subsetting, accessibility mask, thinning, PLINK recode, chromosome renumbering, move to `0_Data/plinkfiles`. Does not run GONE. |
| `1_Scripts/20250901_GONE_analysis_chrom3_free_regions_all_pops.ipynb` | python3 | Reads 30 GONE replicate `Output_Ne_*` files per population, computes per-generation mean and t-based 95% CI across replicates, writes CSVs. |
| `1_Scripts/20250901GONE_artwork_all_pops.ipynb` | python3 | `%run common.ipynb`; reads `Output_Ne_all_populations.csv`; plots 18-panel Ne history (log y, 1e2–1e7) and a 3-population overlay (Daiguene, Gado_Zembe, Mayos), generations <= 500. |
| `1_Scripts/common.ipynb` | python3 | Imports (allel, zarr, seaborn...), `np.random.seed(42)` and `random.seed(42)`, sample metadata load, population label and colour dictionaries. |
| `1_Scripts/old/` | - | Empty directory. |

### 1.2 Tools

- GONE1-style pipeline (not GONE2) produced the outputs. The GONE binaries and wrapper are not in this repo. See Section 4.
- Python: pandas, scipy.stats, seaborn, matplotlib, scikit-allel, zarr, ipytree (common.ipynb import), h5py, numcodecs.
- bcftools (`view -S`, `view -T`, `concat --threads 16`), tabix, PLINK 1.9-style flags (`--allow-extra-chr`, `--thin-count`, `--recode`, `--threads`).

### 1.3 Pipeline stages (20250827_Gone.ipynb, code order)

1. `bcftools view -S Metadata/{daiguene,mayos,gado_zembe}_samples.txt` on `0_Data/vcf/multiallelic/ag1000g.phase2.ar1.pass.3{L,R}.vcf.gz` -> `...3{L,R}.{pop}.vcf.gz`. Note: the Gado file is `gado_zembe_samples.txt`.
2. `tabix` on those per-arm VCFs.
3. `bcftools view --threads 16 -T 0_Data/accessibility/accessibility.pass.3{L,R}.vcf.gz` -> `...{pop}.acc.vcf.gz` (accessible-site mask).
4. `bcftools concat` 3L + 3R -> `ag1000g.phase2.ar1.pass.chrom3.{pop}.acc.vcf.gz`.
5. `plink --vcf ... --allow-extra-chr --thin-count 1000000 --recode --threads {16|8}` -> `plink_{Daiguene,Mayos,Gado_Zembe}_chrom3_filtered.{map,ped}`.
6. awk renumbers chromosome codes and sets SNP id = row number (`$2=NR`). Mapping differs by population (see 5.2).
7. `mv plink* 0_Data/plinkfiles`.

Stage 5 uses 1,000,000 randomly thinned SNPs per population. No `--seed` is given. Verified on disk: `0_Data/plinkfiles/` holds the 3 populations x 4 files, and each `.map` has exactly 1,000,000 lines.

Not on disk: `0_Data/vcf/multiallelic/`, `0_Data/accessibility/`, and `0_Data/vcf/biallelic_accessible/` are all empty. The raw inputs for this notebook cannot be re-run from this repo as it stands.

### 1.4 Inputs

- GONE input (PLINK, chromosome 3 = arms 3L + 3R): `0_Data/plinkfiles/plink_{Daiguene,Gado_Zembe,Mayos}_chrom3_filtered.{map,ped,nosex,log}`. Mayos/Gado are 3L+3R; Daiguene is also 3L+3R.
- Sample lists: `Metadata/daiguene_samples.txt`, `Metadata/mayos_samples.txt`, `Metadata/gado_zembe_samples.txt`. Line counts (`wc -l`, newline-terminated): 85 / 68 / 94. These probably match the 86 / 69 / 95 individuals in the DADI popfile (missing trailing newline), but this was not checked.
- Metadata: `Metadata/ag1000g.samples.meta.for.diversity.csv` (;-separated, common.ipynb), `Metadata/samples.all.div.csv` (artwork).
- Recombination rate / genetic map: none in these notebooks. GONE gets the rate from its wrapper parameter (`cMMb=2.4`, Section 4). The `.map` files carry the PLINK map from VCF positions (no cM column is set in this notebook).
- Chromosome/regions: chromosome 3 (3L + 3R) only. The notebook names say "free_regions", but no code in the analysis notebook filters regions. Verified by grep of its code cells.

### 1.5 GONE inputs and output set on disk

- `0_Data/GONE/chrom3_24cM/`: 2163 files. Per population (18 populations) there are 30 replicates x 4 file types: `OUTPUT_plink_<pop>_chrom3_<i>`, `Output_Ne_plink_<pop>_chrom3_<i>`, `Output_d2_plink_<pop>_chrom3_<i>`, `outfileHWD_plink_<pop>_chrom3_<i>`, with i = 1..30.
- Populations: AOcol, BFcol, BFgam, CIcol, Daiguene, FRgam, GAgam, GHcol, GHgam, GM, GNcol, GNgam, GQgam, GW, Gado_Zembe, KE, Mayos, UGgam.
- Extra unnumbered GW set: `OUTPUT_plink_GW_chrom3`, `Output_Ne_plink_GW_chrom3`, `Output_d2_plink_GW_chrom3`. Not referenced by any notebook.
- No GM-gam (`GMgam`) inputs. An empty file `2_Results/chrom3_24cM/Output_Ne_GMgam_chrom3_all.csv` (1 byte) is left over.
- The Ne file header is `Ne averages over 40 independent estimates.` followed by `Generation<TAB>Geometric_mean`. Each generation row is one value.
- Ne file lengths (wc -l, including 2 header lines): 651 to 739 lines.
- `Output_d2_*` header: `rec.rate_c observed_d2 adjusted_d2` with recombination-distance bins (diagnostic of the LD-to-c fit).
- `outfileHWD_*`: two-line summary (sample and population HWD).

### 1.6 Parameters (in code)

- Pipeline: `Output_*` replicates are 30 (loop index 1..30 in the wrapper and in `process_population(num_files=30)`).
- Analysis notebook: `calculate_statistics` uses a 95% t-interval (`stats.t.interval(0.95, n-1, ...)`) over the 30 replicates per generation. `dropna(axis=0)` drops any generation where any replicate is missing.
- Artwork: `generation_max=500` (both plots); y-limits 1e2–1e7; log y-scale; 3x6 grid; savefig dpi=900 (png and pdf).
- Artwork: `common.ipynb` seeds `np.random.seed(42)` and `random.seed(42)` (only effective through `%run common.ipynb` at the artwork notebook start).

### 1.7 Bootstraps, replicates, seeds

- GONE "replicates": the 30 wrapper runs per population are the replicate axis. Each GONE run internally averages 40 estimates (`REPS=40`, header text above).
- No bootstraps in this notebook set. The CI is across the 30 replicate runs, not block-bootstrap.
- Seeds: the GONE wrapper (Section 4) writes `num=$RANDOM` to `seedfile` for each run (overwritten each time, not stored with outputs). PLINK `--thin-count` has no seed. The only explicit seed in the Demography notebooks is `common.ipynb` (42), which does not affect GONE.

### 1.8 Outputs

- `2_Results/chrom3_24cM/Output_Ne_<pop>_chrom3_all.csv` for 19 keys (18 populations + `GMgam` stub). Columns: `Geometric_mean_1 ... _30` (raw replicate matrix, no generation column; row index = generation - 1).
- `2_Results/chrom3_24cM/Output_Ne_all_populations.csv` (`population,GEN,NE,lower_95,upper_95`). Rows per population: AOcol 650, BFcol/BFgam/CIcol/Daiguene/GM/GNgam/Gado_Zembe/Mayos/UGgam 676, GAgam 661, GHcol 671, GHgam 655, GQgam 649, GW 670, GNcol 524, KE 496, FRgam 477.
- Figures written by the artwork notebook to `2_Results/chrom3_24cM/demographic_history_{all_populations,three_populations}.{png,pdf}`. Actual files are in `2_Results/figures/` (dated 2025-09-08). Nothing in `chrom3_24cM/` contains PNG/PDF.
- `2_Results/figures/GONE_Plot_chrom3_free_24cM.png` (2025-09-01): no code cell in the three notebooks writes this filename. Generating code is missing from the repo.

### 1.9 Contradictions and dead code (9_Demography)

1. **GEN is off by one.** `process_population` reads with `usecols=[1]` (Geometric_mean only). The generation column is dropped, so `GEN` is the 0-based DataFrame index. Verified: first row of `Output_Ne_all_populations.csv` is `AOcol,0,...`, but the GONE file's first generation is labelled `1`. Every `GEN` value is one less than the true generation. `generation_max=500` filters on these labels.
2. **Raw CSVs do not store generation labels.** `Output_Ne_<pop>_chrom3_all.csv` has no generation column, so the labelling in (1) is the only record.
3. **Figure paths.** The artwork notebook saves to `2_Results/chrom3_24cM/`, but the figures are in `2_Results/figures/`. The files were moved after the run, or the paths are stale.
4. **Notebook newer than outputs.** Analysis notebook mtime 2025-11-20, outputs 2025-09-01. Current code may not match what produced the CSVs (not verified by re-running).
5. **Stub output.** `Output_Ne_GMgam_chrom3_all.csv` is 1 byte. No `GMgam` input exists.
6. **Inputs missing.** Raw VCF, accessibility, and `biallelic_accessible` folders are empty (see 1.3).
7. **Chromosome-code mapping inconsistent across populations.** Daiguene 3L->3, 3R->4 (verified in its `.map`). Mayos and Gado 3L->1, 3R->2 (verified in Mayos `.map`). The comments in all three awk cells say "2L->1, 2R->2, 3L->3, 3R->4", which does not match Mayos/Gado code.
8. **Case mismatch for Gado.** The awk cell reads `plink_Gado_zembe_chrom3_filtered` but the PLINK step writes `plink_Gado_Zembe_chrom3_filtered`. Works on case-insensitive macOS filesystems, fails on case-sensitive ones.
9. **Dead code in artwork notebook.** `populations` is redefined in cell 11; `population_names` (cell 4), `indices`/`order` (cells 15–16) are unused; `plot_three_populations_overlay` (cell 23) is superseded by `..._clean_names`. A leftover comment mentions "Abwam and Agamb" (other species).
10. **Name variants for Gado.** `Gado_Zembe` (GONE paths, analysis, artwork keys), `Gado_Badzere` (artwork `population_names` value and plot label), `Gado Badzere / Zembe Borongo` (common.ipynb). `population_names` in the artwork notebook is never used.

## 2. 5_DADI_Panmixia_test (easySFS, dadi, panmixia tests)

The directory `README.md` is 0 bytes.

### 2.1 Scripts (`1_Scripts/`)

| File | Kind | Role |
|---|---|---|
| `create_popfile_cameroon.py` | script | Writes `1_Scripts/cameroon_populations.popfile.txt` from `Metadata/{daiguene,mayos}_samples.txt` only (no Gado). |
| `run_easySFS.sh` | script | `./easySFS.py -i <3R Daiguene biallelic VCF> -p <popfile> --preview -a`. |
| `panmixia_test_cameroon_pairwise.py` | script | Main test: 3 pairs (Daiguene–Mayos, Daiguene–Gado_zembe, Mayos–Gado_zembe), folded 2D SFS, chi2 vs `scramble_pop_ids()`, null = block-bootstrap. Writes all `2_Results/*` pairwise outputs and the summary CSV. |
| `panmixia_test_daiguene_mayos_only.py` | script | Same method, Daiguene–Mayos only. Writes to `Daiguene_vs_Mayos.*` names (same as the pairwise script) and `panmixia_test_daiguene_mayos_only.csv`. |
| `Spectrum.py` | module | Vendored dadi `Spectrum` (header: "poached from dadi ... retained only what's necessary for easySFS", dated 1/28/23). Not imported by any script in `1_Scripts/` top level; imported by `old/easySFS.py`. |
| `fs_from_data.ipynb` | notebook | Extracts 2D SFS, folds, bootstraps, subsamples; chi2/null/p-value cells are commented out (see 2.7). |
| `Daiguene_Mayos.ipynb` | notebook | dadi tutorial template (YRI/CEU), not Cameroon data (see 2.7). |
| `20250827_panmixia_dadi_test.ipynb` | notebook | 2-population data, 3-population model code, AIC/LRT, FST. Latest notebook by name. |
| `test_panmixia_among_2pop.ipynb` (top level, also in `old/`) | notebook | Anopheles "rose" template (LPdom/LPfor/LBVwil), permutation null (1000 files), `/home/daron` paths. Not Cameroon. |
| `old/` | dirs | 2014, 2015, 2016 notebook folders plus `easySFS.py`, `fs_from_data.py`, `test_panmixia_among_2pop.ipynb` (out of scope per ticket). |
| `__pycache__/` | cache | cpython-313 .pyc for three scripts. |

The .py scripts read the popfile from `2_Results/`; the 20250827 notebook uses a relative `cameroon_populations.popfile.txt` (see 2.7).

### 2.2 Tools

- dadi (`make_data_dict_vcf`, `fragment_data_dict`, `bootstraps_from_dd_chunks`, `Spectrum.from_data_dict`, `scramble_pop_ids`, `Anscombe_Poisson_residual`, `Plotting.plot_2d_comp_multinom`, `Inference.optimize_log`, `Godambe` in notebooks). Version not recorded in repo.
- easySFS (`old/easySFS.py`, requires local `Spectrum.py`): preview run only in `run_easySFS.sh`. `-a` is "keep all SNPs within each RAD locus" (not a biallelic filter). Required here because a single-chromosome VCF otherwise exits with ERROR_ONE_CHROM (easySFS line 384).
- scipy `curve_fit`, pandas, matplotlib (Agg backend), numpy.

### 2.3 Inputs

| Input | Used by | Exists on disk |
|---|---|---|
| `0_Data/vcf/biallelic/CMgam/ag1000g.phase2.ar1.pass.biallelic.CMgam.3R.vcf.gz` (+ `.tbi`) | easySFS sh, pairwise py, daiguene_mayos py | Yes |
| `0_Data/vcf/biallelic/CMgam/ag1000g.phase2.ar1.pass.biallelic.CMgam.3L.vcf.gz` (+ `.csi`) | none in scripts | Yes (3L not used) |
| `...biallelic.CMgam.acc.region.maf01.3R.vcf.gz` | 20250827 notebook | No |
| `...biallelic.CMgam.acc.3R.vcf.gz` (commented out) | 20250827 notebook | No |
| `...biallelic.CMgam.acc.chrom3.vcf.gz` | fs_from_data.ipynb | No |
| `2_Results/cameroon_populations.popfile.txt` (Daiguene 86, Gado_zembe 95, Mayos 69 = 250) | pairwise py, daiguene_mayos py, fs_from_data.ipynb (see 2.7) | Yes |
| `1_Scripts/cameroon_populations.popfile.txt` (Daiguene 86, Mayos 69 = 155; no Gado) | created by create_popfile_cameroon.py | Yes |
| `Metadata/*_samples.txt` (Daiguene, Mayos, Gado_zembe) | create_popfile | Yes |
| Recombination rate / genetic map | none (SFS and bootstraps are not LD-aware) | n/a |
| Ancestral/outgroup | none. `polarized=False` everywhere; "pas d'allele ancestral/outgroup annote dans ce VCF" | n/a |

Chromosome/regions: 3R only (pairwise, daiguene_mayos, run_easySFS). The 20250827 notebook name says "3R" but uses an "acc.region.maf01" file. fs_from_data uses `chrom3` (3L+3R). 10,752,701 sites loaded from the 3R VCF (log).

### 2.4 Parameters

Pairwise script (`panmixia_test_cameroon_pairwise.py`), the authoritative version:
- `sample_sizes` (projection, chromosomes): Daiguene 80, Mayos 60, Gado_zembe 80. Log spectrum shapes (81,61), (81,81), (61,81) match.
- Docstring says population sizes are Daiguene 86, Mayos 69, Gado 95. Those are individuals, not projections.
- `N_BOOT = 200`, `CHUNK_SIZE = 500_000` bp. Log: 107 genomic blocks.
- SFS: folded (`polarized=False`).
- Statistic: `chi2_stat(fs, scramble_pop_ids(fs))`, `variance = max((a+b+1e-6)/2, 1e-6)`, sum of (a-b)^2/variance.
- p-value: fraction of null >= observed. Interpretation labels at 0.001, 0.01, 0.05.
- Residuals: `Anscombe_Poisson_residual(..., mask=0.1)`; gaussian fit; 3 sigma limit.

Daiguene–Mayos script: same statistic, `ns = 80, 60`, `N_BOOT=200`, `CHUNK_SIZE=500_000`.

20250827 notebook: projection `int(n_ind * 2 * 0.8)` (Daiguene 137, Mayos 110 by formula; not the 80/60 used by the .py scripts). Optimizer `optimize_log(..., maxiter=100)`, 3 restarts (`np.random.random()` perturbation, no seed). `pts_l = [40,50,60]`. Bounds set per model.

fs_from_data notebook: `ns=[40,40]` (comment says "Daiguene projected to 85, Mayos to 69"). Bootstraps `Nboot=100`, `chunk_size=2e6`. Subsample `ns//2` per pop.

### 2.5 Replicates, bootstraps, seeds

- Bootstraps: block bootstrap, `dadi.Misc.bootstraps_from_dd_chunks` with `N_BOOT=200` (py); 100 with 2 Mb chunks (notebook fs_from_data, commented-out code); 2 for subsample bootstrap (notebook).
- Null distribution: 200 bootstrap spectra per pair, each scrambled and compared to its own chi2. Not a permutation of the observed.
- Seeds: none. No `np.random.seed` in DADI .py files. The 20250827 notebook uses `np.random.random()` unseeded for optimizer restarts. dadi bootstraps unseeded. Results are not reproducible bit-for-bit.
- Runtime (from log): BCF->VCF 3R conversion 10:50 -> 11:13 (about 23 min, 250 samples). Pairwise run 2026-09-11 10:40:16 -> 11:19:37 (about 39 min, 3 pairs x 200 bootstraps). A first pairwise attempt was killed (`Killed: 9`) at 2026-09-10 11:14 (log line 3).

### 2.6 Outputs (`2_Results/`)

- `panmixia_test_results_summary.csv` (current run): columns `populations, chi2_observed, pvalue, n_bootstrap, chunk_size_bp`.
  - Daiguene_vs_Mayos: chi2 14,727,180.9; p 0.51
  - Daiguene_vs_Gado_zembe: chi2 14,242,870.9; p 0.50
  - Mayos_vs_Gado_zembe: chi2 14,717,462.8; p 0.505
- `*.nullDistri.txt` (200 lines each). Summary: Daiguene_vs_Mayos mean 1.47e7, sd 5.8e5, range 1.31e7–1.61e7. Daiguene_vs_Gado mean 1.42e7, sd 4.5e5. Mayos_vs_Gado mean 1.47e7, sd 4.9e5. The observed chi2 sits at the centre of each null, so p is about 0.5 for all three.
- `*.model-data.comparison.pdf`, `*.chi2Distri.pdf`, `*.residuals.pdf` (3 pairs each).
- `Daiguene_vs_Mayos.residuMatrix.melt.tab` (from fs_from_data cell 18, outlier mask).
- `panmixia_test_daiguene_mayos_only.csv`: columns `chi2_observed, pvalue, n_permutations`; values chi2 = 0.0, p = 1.0, n = 100. This format is not produced by the current `..._only.py` (which writes `n_bootstrap` and `chunk_size_bp`). Stale output from an older permutation-based version, and the chi2 = 0 / p = 1 values match the degenerate case the script docstring warns about.
- `cameroon_populations.popfile.fs` and `.folded.fs` (2 Feb 2026): 2D SFS Daiguene x Mayos, ns 40x40 (fs_from_data cells 5 and 7).
- `easySFS/Daiguene.txt`: table of (projection size, number of SNPs), looks like easySFS `--preview` output (inferred).
- `panmixia_pipeline_run.log`: full run log (Section 2.5).

### 2.7 Contradictions and dead code (DADI)

1. **Two popfiles.** `2_Results/cameroon_populations.popfile.txt` (3 pops, 250 samples) is the one read by the scripts. `1_Scripts/cameroon_populations.popfile.txt` (2 pops, 155 samples) is what `create_popfile_cameroon.py` writes. No script in the repo writes the 3-pop file. Their `cmp` differs.
2. **Sample sizes.** Docstring: 86/69/95 individuals. Code: projections 80/60/80. Notebook 20250827: `int(n*2*0.8)` = 137/110. fs_from_data comment: 85/69, code: 40/40.
3. **Run script path.** `run_easySFS.sh` calls `./easySFS.py` in `1_Scripts/`, but `easySFS.py` is in `1_Scripts/old/`. Fails as written unless run from `old/`.
4. **Comment vs flag.** `run_easySFS.sh` says "only retains bi-allelic SNPs"; the flag `-a` keeps all SNPs. The biallelic filter comes from the input VCF path, not easySFS.
5. **Name collision.** Pairwise script and `..._daiguene_mayos_only.py` both write `Daiguene_vs_Mayos.nullDistri.txt` and `Daiguene_vs_Mayos.chi2Distri.pdf`. Running the single-pair script overwrites the pairwise outputs for that pair.
6. **Stale CSV.** `panmixia_test_daiguene_mayos_only.csv` (see 2.6).
7. **20250827 notebook is a multi-population template.** `POPULATIONS = ["Daiguene","Mayos"]` (2 pops), but `isolation_3pop` and `migration_stepping_stone` build 3-population models and use `fs_3D` with 2 sample sizes. Also `pop_ids, ns = ['YRI','CEU'], [20,24]` (cell 12, dadi tutorial leftover), climate labels "Humide / Semi-aride / Aride" (cells 22, 36, 40) that do not match the two Cameroon populations. Reads `acc.region.maf01.3R` (missing).
8. **Daiguene_Mayos.ipynb is the dadi YRI/CEU tutorial.** Loads `YRI_CEU.fs` and `bootstraps/{00..99}.fs` (absent), hard-coded tutorial best-fit parameters (`popt = [1.880, 0.0724, ...]`), and `pop_ids=('YRI','CEU')` in plots. Does not analyse Daiguene/Mayos. Name is misleading.
9. **fs_from_data.ipynb.**
   - Cells 11–14, 16 (partly) and 18 are commented out, but cells 17 and 19 use `fs_scrambled` (undefined as written), so they raise NameError.
   - Cell 9 and cell 10 pass `cameroon_populations.popfile.folded.fs` (a spectrum file) as the popfile argument to `make_data_dict_vcf` and `bootstraps_subsample_vcf`. This is a bug as written.
   - Cell 3 reads `acc.chrom3.vcf.gz` (missing).
   - Cell 20 hard-codes `/home/daron/...` and `LBVdom`/`LPdom` (other dataset).
10. **test_panmixia_among_2pop.ipynb (top level and old/).** Anopheles "rose" data (LPdom/LPfor/LBVwil), `/home/daron` paths, `dadi_permuted/` inputs (absent). The chi2 expression `np.sqrt((fs+fs_scram/2))` has a misplaced parenthesis (divides by `sqrt(fs + scram/2)`, not `sqrt((fs+scram)/2)`), and uses `fs.scram` attribute hack in cells 14-15.
11. **Null construction (observation only).** Docstrings say the block-bootstrap replaces repeated `scramble_pop_ids()` calls because the latter is deterministic (zero-variance null). The observed chi2 lies near the centre of each bootstrap null, which gives p about 0.5.
12. **Shebangs** in all `.py` files point to `/Users/loic/research/project/Ag1000gCM_PopGen/venv/bin/python`; the log shows `python3`.
13. **Spectrum.py** header says "poached from dadi", with the dadi BSD licence text. Vendored copy, not the dadi package.

## 3. Summary of DADI test results (for the ticket)

- No pair rejected panmixia: p = 0.50 to 0.51 for all three pairs (200 block-bootstrap replicates, 500 kb blocks, 3R, folded, 80/60/80 projections).
- Null distributions are centred on the observed chi2 (see 2.6).

## 4. GONE invocation

### 4.1 What Ag1000g uses (GONE1-style, inferred)

- No GONE run script in `9_Demography`. The `chrom3_24cM` output naming matches a sibling project's GONE1 wrapper exactly. The wrapper and its parameter file are in:
  - `/Users/loic/research/project/bwambae/2_Analysis/17_Demography/GONE/4_Results_2.4cM/script_GONE.sh` (GONE1 shell pipeline, calls `./PROGRAMMES/MANAGE_CHROMOSOMES2`, `LD_SNP_REAL3`, `SUMM_REP_CHROM3`, `GONEparallel.sh`).
  - `.../4_Results_2.4cM/INPUT_PARAMETERS_FILE`
  - `.../4_Results_2.4cM/run_GONE_on_list.sh` and `12_run_GONE.sh`: the loop that runs the wrapper 30 times and renames outputs to `Output_Ne_<name>_<i>`, `Output_d2_<name>_<i>`, `OUTPUT_<name>_<i>`, `outfileHWD_<name>_<i>`. Same as Ag1000g.
- Parameters in that INPUT_PARAMETERS_FILE: `PHASE=2`, `cMMb=2.4`, `DIST=1` (Haldane), `NGEN=2000`, `NBIN=400`, `MAF=0.0`, `ZERO=1`, `maxNCHROM=-99`, `maxNSNP=50000`, `hc=0.05`, `REPS=40`, `threads=-99`.
- Ag1000g `Ne` headers say "averages over 40 independent estimates", consistent with `REPS=40`. `chrom3_24cM` probably means cM/Mb = 2.4 (inferred from the sibling's `4_Results_2.4cM`).
- **The Ag1000g run's own parameter file is not in the repo.** These values are from the sibling project and are not confirmed for Ag1000g.
- Runtime in the sibling project's `timefile`: LD step 4247 s, GONE step 54 s. SLURM job for `12_run_GONE.sh`: 15 days 23 h, 16 CPUs, 64 GB. Ag1000g has no SLURM script.

### 4.2 GONE2 (current binary, not used by Ag1000g)

- No GONE2 run is in `1_Analyses/9_Demography`.
- GONE2 binary on this machine: `/Users/loic/GONE2/gone2` (also `gone2_tui`, `gone2.cpp`, `Makefile`, `lib/`, `docs/`).
- Only GONE2 batch invocation found in the research tree: `/Users/loic/research/project/An_farauti/scripts/run_GONE2_local.sh` (another species; reference only). Invocation:
  - Binary: `GONE2_BIN="/Users/loic/GONE2/gone2"`
  - Input: PLINK `.ped` per population, `data/populations/<pop>.ped` (no separate parameter file)
  - Command per run i in 1..N (default 30): `gone2 -t <THREADS_PER_RUN=4> -g 0 -r <RECOMB_RATE=2.4 cM/Mb> -S <i> -o <OUT_DIR>/<pop>_run<i> [extra args] <data.ped>`
  - `-S i` is the seed per run; `-r` constant recombination rate; `-g 0`.
  - Outputs: `<prefix>_GONE2_{Ne,d2,STATS}`; batches of `MAX_PARALLEL=7` runs.
  - Sets `ulimit -s` to hard limit (stack overflow on macOS for large inputs).
- Flags are as used in that script; not checked against `gone2 -h`.

## 5. Out of scope

- `5_DADI_Panmixia_test/1_Scripts/old/`: 2014, 2015, 2016 dated folders (dadi notebooks, e.g. `20141111_dadi_folded_filt_*`, `20150804_dadi_two_pop.ipynb`, `20161010_dadi_diff_ascert.ipynb`), plus `easySFS.py`, `fs_from_data.py`, `test_panmixia_among_2pop.ipynb`. Not inventoried further, per ticket.
- `9_Demography/1_Scripts/old/`: empty.
