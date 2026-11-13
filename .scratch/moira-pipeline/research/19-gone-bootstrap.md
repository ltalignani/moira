# Ticket 19: bootstrap traces for GONE/GONE2 in BLAG_Conklin

Read-only exploration of `/Users/loic/research/project/BLAG_Conklin`. Nothing under `/Users/loic/research/` was modified.

## Summary

- The repo contains one bootstrap pipeline. It is for **GONE1** (not GONE2), in the legacy *Limosa lapponica* top-100 scaffold dataset. It resamples the 100 pseudo-chromosomes with replacement, with 100 replicates per population, 8 populations, and seed 42.
- Per replicate, the 30 GONE1 runs are averaged (arithmetic mean). The 2.5/97.5 percentiles across the 100 replicate means give the interval.
- No GONE2 invocation in the repo uses `-S`, and no GONE2 run is bootstrapped. The GONE2 HUGO results use 30 independent runs and a t-interval.
- The bootstrap is documented as a motivated design in the README (Phase 3b), but the HUGO README states it "has not yet been reproduced on the HUGO VCF." The raw replicate outputs are absent locally. Only aggregated bootstrap CSVs exist.
- The repo does not cite a paper for the bootstrap method. The README describes it as a block/chromosome bootstrap, with no reference.

## 1. Files that carry the bootstrap trace

| File | Role |
|---|---|
| `/Users/loic/research/project/BLAG_Conklin/Demography/1_Scripts/legacy/generate_bootstrap_plink.py` | Generates the replicate PLINK files (resampling). |
| `/Users/loic/research/project/BLAG_Conklin/slurm_scripts/prepare_GONE1_bootstrap_array.sh` | Pre-submission check for the bootstrap inputs and output dirs. Its header refers to a non-existent `run_GONE1_bootstrap_array.sh` and to `Demography/1_Scripts/generate_bootstrap_plink.py` (path without `legacy/`). |
| `/Users/loic/research/project/BLAG_Conklin/slurm_scripts/run_GONE1_bootstrap_sequential.sh` | Sequential SLURM job that runs GONE1 on every replicate. |
| `/Users/loic/research/project/BLAG_Conklin/Demography/1_Scripts/legacy/GONE1_bootstrap_analysis.ipynb` | Aggregation (code cells 1-11). |
| `/Users/loic/research/project/BLAG_Conklin/Demography/1_Scripts/legacy/GONE1_bootstrap_artwork.ipynb` | Figures of the bootstrap band and individual replicate curves. |
| `/Users/loic/research/project/BLAG_Conklin/README.md` lines 162-237 (Phase 3 limitations and Phase 3b) | Motivation, parameter table, run instructions. |
| `/Users/loic/research/project/BLAG_Conklin/README_EN.md` lines 162-237 | English version of the same section. |
| `/Users/loic/research/project/BLAG_Conklin/Demography/2_Results/legacy/GONE1_bootstrap/` | Aggregated outputs only (see section 7). |

Other bootstrap mentions (not GONE-related, for disambiguation):

- `/Users/loic/research/project/BLAG_Conklin/PopStructure/1_Scripts/PopStructure_analysis_HUGO.ipynb` lines 367-387: `N_BOOTSTRAP = 1000`, `rng = np.random.default_rng(42)`, resampling of loci for Fst CIs. This is FST, not Ne.
- `/Users/loic/research/project/BLAG_Conklin/PopStructure/3_Dashboard/PopStructure_dashboard_HUGO.html` lines 232-1523: the same FST bootstrap, described in the dashboard.
- `/Users/loic/research/project/BLAG_Conklin/docs/superpowers/specs/2026-08-19-gone-dashboard-tabs-design.md` lines 119-126: states that the HUGO GONE1/GONE2 CIs are **not** bootstrap, and that the legacy bootstrap folder plays no role in the HUGO numbers.

## 2. What is resampled

Source: `generate_bootstrap_plink.py` lines 72-135, `bootstrap_population()`.

- **Unit: whole chromosomes (pseudo-chromosomes = top-100 scaffolds).** Each replicate draws `n_chrs` chromosomes **with replacement** via `rng.choice(chromosomes, size=n_chrs, replace=True)` (line 114). Here `n_chrs` is the number of distinct chromosomes in the input map.
- **Within-chromosome SNP order is kept.** Every SNP of a drawn chromosome is copied in original order (lines 120-124).
- **Renumbering.** Drawn chromosomes are renumbered 1..n in draw order (`enumerate(sampled, start=1)`, line 120). Positions (`cm`, `pos`) are copied unchanged. Duplicated chromosomes therefore appear as separate chromosomes with identical SNPs.
- **Genotype columns.** The `.ped` genotype columns are reordered to match, using `ped_col_order` (lines 99-106, 124, 133). Header fields (first 6 columns) are kept.
- **Individuals are not resampled.** All individuals in each population `.ped` are kept in every replicate.
- **SNPs are not resampled individually.** The script's docstring (lines 6-7) and the README (lines 191-192) state that individual-SNP resampling would break within-chromosome LD, so it is not done.

Input: `{base}/data/legacy/plink_GONE1_Llapponica_top100/{pop}.map/.ped` (generator line 10).

Output: `{base}/data/legacy/plink_GONE1_bootstrap/{pop}/{pop}_bs{001..100}.map/.ped` (generator line 11).

The README (line 170) says the top-100 scaffolds contain 24.9% of SNPs after remapping. The README (line 170) also states the 100 scaffolds carry about 31 SNPs each.

## 3. Number of replicates

- Default `--n 100` (generator line 184). Populations: `boh, isl, limC, limE, limW, melC, melNE, melW` (generator line 41; 8 pops).
- The `.map`/`.ped` pair count is 8 × 100 × 2 = 1,600 files (generator line 220 and README line 223).
- Replicate count is also hard-coded as `N_BOOTSTRAP=100` in `run_GONE1_bootstrap_sequential.sh` (line 56) and `prepare_GONE1_bootstrap_array.sh` (line 24).

## 4. Seeds

- Generator: `np.random.default_rng(args.seed)` (line 212), `--seed` default **42** (line 182). **One** RNG object is created and shared across all populations. So each population's draws follow the previous population's draws within one run. Re-running with a different `--pops` subset changes the draws for later populations.
- README seed row: "Graine aléatoire 42 (reproductible)" (`README.md` line 201; `README_EN.md` line 201: "Random seed | 42 (reproducible)").
- The GONE1 runs themselves are not seeded. `run_GONE1_bootstrap_sequential.sh` calls `script_GONE.sh` without any seed argument (line 107). GONE1 run-to-run variation comes from GONE's internal randomness, per README line 162.
- `common.ipynb` (legacy) sets `np.random.seed(42)` and `random.seed(42)` (`Demography/1_Scripts/legacy/common.ipynb` lines 40-42). This affects only notebook-level randomness, not GONE.

## 5. Aggregation and intervals

Source: `GONE1_bootstrap_analysis.ipynb`, cells 4, 6, 8, 9.

1. For each replicate `bsNNN`, load the `N_RUNS = 30` files `Output_Ne_{pop}_bs{NNN}_{i}` (cell 6). Skip the first line and use the `Generation`/`Geometric_mean` columns.
2. Per replicate, take the **arithmetic mean** of the available runs (`df_runs.mean(axis=1)`, cell 6). Missing runs are skipped; a replicate with zero runs is dropped.
3. Stack the 100 replicate means into `df_wide` (GEN × bs001..bs100), saved as `Output_Ne_{pop}_bootstrap_raw.csv` (cell 8).
4. Per generation (`df_stats`, cell 6):
   - `NE` = mean across replicates,
   - `lower_95` = 2.5th percentile, `upper_95` = 97.5th percentile across replicates (`quantile(0.025/0.975, axis=1)`).
   - The comment on line 180 calls this the "méthode bootstrap standard" (standard percentile bootstrap).
5. Saved as `Output_Ne_all_populations_bootstrap_stats.csv` (cell 9).

Note: `NE` is the arithmetic mean of replicate means, not a median or a geometric mean. The input GONE columns are `Geometric_mean`, so the per-run value is a GONE geometric-mean Ne, and the averaging over runs and replicates is arithmetic.

Contrast with the HUGO 30-run method (from `docs/superpowers/specs/2026-08-19-gone-dashboard-tabs-design.md` lines 119-122): mean ± 95% CI from a t-distribution over 30 independent runs, via `scipy.stats.t.interval` in `calculate_statistics_robust()`, in `GONE{1,2}_analysis_HUGO.ipynb`. The 4-pop spec (`docs/superpowers/specs/2026-09-17-4pop-combined-gone-analysis-design.md` lines 60-78) describes "geometric-mean Ne + 95% CI" for GONE2 4-pop. These two descriptions differ. I did not verify the HUGO notebook code directly, since the ticket scope is the bootstrap trace.

## 6. GONE / GONE2 invocation and parameters

### GONE1 bootstrap (the only bootstrap pipeline)

- Executable: `script_GONE.sh <BASENAME>` run from `/shared/projects/invalbo/GONE/Linux` (`run_GONE1_bootstrap_sequential.sh` lines 27-29, 53, 73-75). Not the GONE2 binary.
- Each replicate is symlinked into `GONE1_DIR` as `{pop}_bs{NNN}.ped/.map` (lines 92-101). Symlinks are removed after the 30 runs (line 125).
- Each run: `bash script_GONE.sh "${BASENAME}"` (line 110), then outputs renamed to `Output_Ne_{BASENAME}_{i}`, `Output_d2_…_{i}`, `OUTPUT_…_{i}`, `outfileHWD_…_{i}` and moved to `results/GONE1_bootstrap/{pop}/` (lines 115-119).
- No `-S`, `-s`, `-i`, `-x`, `-r`, `-M`, or `-g` options exist for GONE1 in this pipeline. GONE1 parameters live inside `script_GONE.sh` (not in the repo). I could not read that file, because it is on the cluster and not in this repo.
- Sequential only: GONE1 uses fixed temporary filenames (`outfileHWD`, `OUTPUT_*`), so parallel runs would collide (README lines 226-232, run script header lines 5-9).

### GONE2 (no bootstrap)

Binary: `/Users/loic/GONE2/gone2` (local), `./gone2` (cluster). Options documented in `slurm_scripts/run_GONE2.sh` lines 22-41 and `Demography/1_Scripts/archive/run_GONE2_sequential.sh` lines 21-67: `-g`, `-x`, `-b`, `-i`, `-s`, `-t`, `-l`, `-u`, `-e`, `-r`, `-M`, `-o`, `-S`.

Invocations found in the repo:

| File | Invocation | Notes |
|---|---|---|
| `slurm_scripts/run_GONE2_array.sh` line 98 | `./gone2 -t 32 -g 0 -r 1.0 -o "${PREFIX_OUT}" "${DATA_FILE}"` | SLURM array, 8 pops × 30 runs = 240 tasks (`#SBATCH --array=1-240%20`, line 8). Walltime `18:30:00` (line 4). |
| `slurm_scripts/run_GONE2.sh` line 73 | `./gone2 -t 32 -g 0 -r 2.4 -o results/APA APA.ped` | Single run, example-like. Walltime `02:30:00` (line 5). |
| `Demography/1_Scripts/archive/run_GONE2_array.sh` line 100 | `./gone2 -t 32 -g 0 -r 2.4 -o ...` | Archived; `-r 2.4`. |
| `scripts/run_GONE2_local_4pop.sh` line 36 (inside the loop) | `"$GONE2_BIN" -t 8 -g 0 -r 1.0 -o "$PREFIX" "$DATA_FILE"` | 4 pooled pops × 30 runs, sequential, local. |
| `scripts/run_GONE2_tui_local.sh` line 36 | `exec "$GONE2_TUI" -t "$THREADS" -g 0 -r 1.0 -E -o ...` | Interactive TUI, exploratory. Extra flags passed via `-- ...` (example: `-M 0.05`). |

Parameter values in the GONE2 invocations: `-g 0` (unphased diploids, consistent across all scripts), `-r 1.0` (constant 1.0 cM/Mb) for HUGO, `-r 2.4` in the archive and in `run_GONE2.sh`. `-t` is 32 on the cluster and 8 or `hw.physicalcpu` locally.

Seeds: no GONE2 invocation passes `-S` (confirmed by grep over all shell scripts and notebooks). GONE2 therefore takes its seed from the system, per the option description in `run_GONE2.sh` line 40-41. Run-to-run variation in the 30 runs comes from that system seed.

`-s` (SNP subsampling) and `-i` (individual subsampling) are not used in any invocation. The HUGO subsampling is done upstream in the PLINK prep notebooks (`GONE2_plink_prep_HUGO.ipynb`, `GONE2_plink_prep_HUGO_4pop.ipynb`), which I did not read beyond the file list, since they are outside the bootstrap trace. `-x` (metapopulation) is not used.

## 7. Runtime and local outputs

- GONE1, per the sequential script comment (`run_GONE1_bootstrap_sequential.sh` lines 31-37): about 18 min per run (taken from `run_GONE_sequential.sh`: 240 runs in 3 days). The script comment estimates 24,000 runs ≈ 7,200 h and recommends submitting per population.
- GONE1, per the README (`README.md` line 231): "partition long, ~130 h avec 32 threads". This is inconsistent with the script comment (see section 9).
- GONE2 walltime requests: 18.5 h per array task (`run_GONE2_array.sh` line 4), 2.5 h for the single-run script (`run_GONE2.sh` line 5). These are SLURM limits, not measured runtimes.
- Local outputs (listed under `/Users/loic/research/project/BLAG_Conklin/Demography/2_Results/legacy/`):
  - `GONE1_bootstrap/Output_Ne_{pop}_bootstrap_raw.csv` for each of the 8 pops (wide: GEN × bs001..bs100, one column per replicate mean).
  - `GONE1_bootstrap/Output_Ne_all_populations_bootstrap_stats.csv` (6,195 data rows, columns `population,GEN,NE,lower_95,upper_95`; line count 6,196 incl. header).
  - `GONE1_bootstrap/figures/GONE1_bootstrap_Ne_all_pops_scaling.{png,pdf}`.
  - `raw/GONE1_bs100/` exists but is **empty**. None of the per-run `Output_Ne_*_bs*_*` files are present locally.
- Replicate PLINK inputs: `data/legacy/plink_GONE1_bootstrap/` is referenced in the generator, the run scripts and the README but is **not present** in the repo tree I listed. I did not check `/shared/...`.

## 8. Paper or reference

- The repo does not cite a paper for the bootstrap method. The README (lines 166-198) describes it as "bootstrap chromosomique par blocs" with no citation. The notebook (cell 4 markdown, lines 13-14) also gives no reference.
- The GONE method itself is not cited in the bootstrap files either. `biblio/` contains PDFs and a review draft (`biblio/BLAG_ReviewDraft_30Jul26.md`), but I did not search them for a GONE or bootstrap citation, since the ticket's question concerns the code and notes. Grep of `biblio/BLAG_ReviewDraft_30Jul26.md` shows only bootstrapping in the NJ tree and random forest sections (lines 85, 95), not for GONE.

## 9. Inconsistencies found (documentation vs code)

1. **Run count.** README table (`README.md` line 200: `Runs GONE1 totaux | 800`; `README_EN.md` line 200 equivalent) versus the script and notebook: 8 pops × 100 replicates × 30 runs = **24,000** GONE1 runs (`run_GONE1_bootstrap_sequential.sh` lines 56-58; `GONE1_bootstrap_analysis.ipynb` cell 4 prints `100 replicates × 30 runs = 3000 runs/pop`). The README's 800 matches one run per replicate, not 30.
2. **Runtime.** README line 233 "~130 h avec 32 threads" versus script comment "≈ 7 200 h". The script comment and README are inconsistent with each other.
3. **Results path.** The sequential script writes to `${BASE_DIR}/results/GONE1_bootstrap/{pop}/` (`run_GONE1_bootstrap_sequential.sh` line 52). The analysis notebook reads from `Demography/2_Results/legacy/raw/GONE1_bs100` (cell 4). The README says `Demography/2_Results/legacy/GONE1_bootstrap/{pop}/` (README line 237). Three different paths are in use.
4. **Generator path.** `prepare_GONE1_bootstrap_array.sh` line 71 says to run `Demography/1_Scripts/generate_bootstrap_plink.py`. The file is at `Demography/1_Scripts/legacy/generate_bootstrap_plink.py`.
5. **Missing script.** `prepare_GONE1_bootstrap_array.sh` lines 6 and 108 refer to `run_GONE1_bootstrap_array.sh`. No file with that name exists; the submitted script is `run_GONE1_bootstrap_sequential.sh`.
6. **Input path.** The generator reads from `data/legacy/plink_GONE1_Llapponica_top100/`, while the run and prepare scripts use `data/plink_GONE1_bootstrap` (no `legacy/`). The generator writes to `data/legacy/plink_GONE1_bootstrap/`.
7. **Aggregation method.** The bootstrap notebook uses an arithmetic mean over runs; the spec for the HUGO and 4-pop GONE2 analyses describes geometric-mean Ne with a t-interval.
8. **Interpretation.** The bootstrap notebook's CI is 2.5/97.5 percentiles over 100 replicate means, each already averaged over 30 runs. The README (line 162) says the 30 runs only capture GONE's internal randomness. So the reported CI describes chromosome-resampling variance (plus averaging), not the run-to-run spread.

## 10. What the directory contains (for the record)

- `README.md`, `README_EN.md`, `CLAUDE.md`, `requirements.txt`, `.gitignore`.
- `Demography/`: `1_Scripts/HUGO/` (GONE1/GONE2 prep, analysis, robustness, artwork notebooks for HUGO and 4-pop), `1_Scripts/legacy/` (bootstrap generator and notebooks, earlier L. lapponica analyses), `1_Scripts/archive/` (old SLURM scripts), `2_Results/HUGO/` (GONE1/GONE2 HUGO outputs, raw per-run files), `2_Results/legacy/` (bootstrap aggregates, top-100 outputs).
- `PopStructure/`: FST/FIS/He/PCA notebooks, CSV results, dashboard HTML.
- `RADloci_mapping_HUGO/`, `RADloci_mapping_legacy/`: mapping pipelines, with tests.
- `slurm_scripts/`: GONE1/GONE2 SLURM scripts, GONE1 bootstrap scripts.
- `scripts/`: local GONE2/GONE1 run scripts (`run_GONE2_local_4pop.sh`, `run_GONE2_tui_local.sh`, etc.).
- `data/`: HUGO and legacy VCF/SAM/reference files.
- `docs/superpowers/`: plans and specs (dashboard tabs, 4-pop GONE analysis, HUGO remapping).
- `biblio/`: PDFs and review draft.
- `wayfinder/gone2-robustness-g/`: ticket map and notes on GONE2 robustness (`map.md`, `tickets/001..003`). I did not read these, since none matched "bootstrap" in a grep, and they match only on "GONE2".

## Sources read

- `/Users/loic/research/project/BLAG_Conklin/Demography/1_Scripts/legacy/generate_bootstrap_plink.py`
- `/Users/loic/research/project/BLAG_Conklin/slurm_scripts/run_GONE1_bootstrap_sequential.sh`
- `/Users/loic/research/project/BLAG_Conklin/slurm_scripts/prepare_GONE1_bootstrap_array.sh`
- `/Users/loic/research/project/BLAG_Conklin/Demography/1_Scripts/legacy/GONE1_bootstrap_analysis.ipynb` (code cells)
- `/Users/loic/research/project/BLAG_Conklin/Demography/1_Scripts/legacy/GONE1_bootstrap_artwork.ipynb` (grep only)
- `/Users/loic/research/project/BLAG_Conklin/README.md` and `README_EN.md` (lines 150-310, 355-410)
- `/Users/loic/research/project/BLAG_Conklin/slurm_scripts/run_GONE2.sh`, `run_GONE2_array.sh`, `run_GONE_sequential.sh`
- `/Users/loic/research/project/BLAG_Conklin/scripts/run_GONE2_local_4pop.sh`, `run_GONE2_tui_local.sh`
- `/Users/loic/research/project/BLAG_Conklin/docs/superpowers/specs/2026-08-19-gone-dashboard-tabs-design.md` (lines 113-130)
- `/Users/loic/research/project/BLAG_Conklin/docs/superpowers/specs/2026-09-17-4pop-combined-gone-analysis-design.md` (lines 55-80)
- `/Users/loic/research/project/BLAG_Conklin/Demography/1_Scripts/legacy/common.ipynb` (grep only)
