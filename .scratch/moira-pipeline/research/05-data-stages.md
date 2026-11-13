# Data stages inventory: 1_Data_cleaning, 0_Data, Metadata

Scope: read-only inventory of `/Users/loic/research/project/Ag1000gCM_PopGen/SNP_analyses/` (Ag1000G phase 2 AR1, Cameroon An. gambiae). Notebook code cells only; no data files opened beyond headers, line counts and `.gz` sample lists. Base path below is `SNP_analyses/` (abbreviated `SA/`).

Scratch scripts used for counts: `/private/tmp/claude-501/-Users-loic-moira/4f2857c3-79ca-4c0b-8cde-2b4a7becd375/scratchpad/{overlap,meta2,meta3}.py`.

## 1. Lineage overview

```
SA/1_Analyses/1_Data_cleaning/results/  (phased VCF, per chrom, whole phase-2 panel + filtered copies)
    ^ convert-shapeit-to-vcf (plink2 --haps), from 0_Data/shapeit (not present: haplotypes/shapeit has X + samples only)
SA/Metadata/CMgam.csv (297) --select-individuals--> CMgam_filtered.csv (250) + included_samples.txt (250)
    --> filter-indv-phased-vcf   -> results/*.phased.<chr>.vcf.filtered.vcf.gz (250 CMgam)
    --> filter-biallelic-vcf     -> 0_Data/vcf/biallelic/CMgam/*.vcf.gz (only 3L, 3R present)
    --> Filter_bcf_for_LocalPCA  -> 0_Data/bcf/*.CMgam.<chr>.bcf (5 chrom) and bcf/maf/*.maf01.bcf
phase-2 AR1 population VCF/zarr (0_Data/zarr, 0_Data/zarr_v3)  -> PCA/diversity/FST/doubleton
haplotypes/shapeit (X only) + haplotypes/zarr (per pop) -> selection scans (rehh, xpehh, h12)
0_Data/plinkfiles (chrom3, per pop)  -> ADMIXTURE, GONE
```

Important: `0_Data/vcf/{phased,multiallelic,biallelic_accessible}` and `0_Data/accessibility` are **empty** (only `.DS_Store`), and `vcf/multiallelic` is empty too. The phased VCFs actually live in `1_Data_cleaning/results/`. Many notebooks still point at the empty folders, so they cannot run from the current tree without restoring inputs.

## 2. 1_Data_cleaning (SA/1_Analyses/1_Data_cleaning)

README: data origin = Sanger `production/ag1000g/phase2/ar1/haplotypes/main/shapeit` (`ag1000g.phase2.ar1.haplotypes.$chr.gz`, `...samples.$chr.gz`); converted from SHAPEIT2 `.haps` to VCF with plink2.

Notebooks (code cells read; paths are absolute and mostly under `/Users/loic/...`, `/Users/loictalignani/...`):

| Notebook | Input | Filters / operation | Output | Consumers |
|---|---|---|---|---|
| `convert-shapeit-to-vcf.ipynb` | `0_Data/shapeit/ag1000g.phase2.ar1.haplotypes.{2L,2R,3L,3R,X}.gz` + `samples.*.gz` (plink2 `--haps --sample --export vcf`) | none; bgzip + tabix | `results/ag1000g.phase2.ar1.phased.<chr>.vcf(.gz)(.tbi)` | filter-indv-phased-vcf |
| `select-individuals.ipynb` | `Metadata/apparentement_Cameroun.csv` (47 rows), `Metadata/CMgam.csv` (297) | drop CMgam samples whose `ox_code` equals an apparentement `Sample_ID` with `_`→`-` (kinship/relatedness exclusion) | `Metadata/CMgam_filtered.csv` (250, `;`-sep), `Metadata/included_samples.txt` (250 ox codes) | filter-indv-phased-vcf, filter-biallelic-vcf, select_inversions.sh (via included list) |
| `filter-indv-phased-vcf.ipynb` | `results/*.vcf.gz` (phased), `CMgam_filtered.csv` | `bcftools reheader` to strip `_suffix` from sample names (`sample.split("_")[0]`), then `bcftools view -S included_samples.txt` | `results/*.vcf.renamed.vcf.gz`, `results/*.vcf.samples.rename.txt`, `results/*.vcf.filtered.vcf.gz` (+csi) | phased-VCF consumers (rehh phased, see 7_SelectionScans/3_Rehh_phased_vcf) |
| `filter-biallelic-vcf.ipynb` | `0_Data/vcf/biallelic/ag1000g.phase2.ar1.pass.biallelic.<chr>.vcf.gz` (not present now) | `bcftools view -S included_samples.txt` -> `...biallelic.CMgam.<chr>.vcf.gz` + tabix; moved to `vcf/biallelic/CMgam/`; accessibility step (`-T accessibility.pass.<chr>.vcf.gz`, uses `O_Data` typo path) writes `...CMgam.acc.<chr>.vcf.gz`; then calls `2_LocalPCA/1_Scripts/bcf_and_index_directory.sh` | `vcf/biallelic/CMgam/` | PCA, DADI, ADMIXTURE, selection, BayPass, LD-decay, Doubleton (see §4) |
| `Filter_bcf_for_LocalPCA.ipynb` | `0_Data/bcf/...CMgam.<chr>.bcf` | `bcftools view -q 0.01:minor` (MAF >= 1%), BCF output, then index | `0_Data/bcf/maf/...CMgam.<chr>.maf01.bcf` (+csi) | LocalPCA (`2_LocalPCA/.../Script_lostruct.sh`) |
| `filter-multiallelic-vcf.ipynb` | `0_Data/vcf/multiallelic/ag1000g.phase2.ar1.pass.{2L,2R,X}.vcf.gz` (missing) | `bcftools view -T accessibility.pass.<chr>.vcf.gz` | `vcf/multiallelic/ag1000g.phase2.ar1.pass.acc.<chr>.vcf.gz` | GeneticDiversity (6_), Pi, Doubleton |
| `filter-multiallelic-vcf-vcf2npy.ipynb` (bash) | `vcf/multiallelic/ag1000g.phase2.ar1.pass.{3R,X}.vcf.gz` | `--include 'N_ALT<=3 && (INFO/AF[0:2]||!AF) && (AC[0:2]||!AC) && (MLEAF[0:2]||!MLEAF) && (MLEAC[0:2]||!MLEAC)'` (limits per-allele INFO arity so vcf2npy works) | `...pass.<chr>.vcf2npy_filtered.vcf.gz` (+tbi) | vcf2npy / diversity |
| `20250729_Filter_VCF_for_diversity.ipynb` | `vcf/multiallelic/ag1000g.phase2.ar1.pass.{3L,3R}.vcf.gz` | (1) `bcftools stats` count; (2) MAF > 0.01 (`bcftools view -i 'MAF>0.01'`) -> `pass.maf01.<chr>`; (3) LD prune with vcftools `--plink`, plink `--indep-pairwise 500 500 0.1` (thresh 0.1 r^2); (4) `bcftools view` on LDpruned VCF -> `pass.maf01.LDpruned.<chr>.vcf.gz`; (5) `bcftools view -T accessibility.pass.<chr>.vcf.gz` -> `pass.acc.<chr>.vcf.gz` | `vcf/multiallelic/*maf01*`, `*LDpruned*`, `*acc*` | Diversity (6_GeneticDiversity), chrom-3 PCA/ROH/LD |
| `select_inversions.sh` (bash) | `vcf/biallelic/CMgam/*.CMgam.<chr>.vcf.gz` (2L, 2R) | `bcftools filter --regions 2L:20000000-42000000` and `2R:19000000-27000000` (inversion regions; 2La 18-40 Mb, 2Rb 19.02-26.76 Mb per header) | `vcf/biallelic/inversions/...CMgam.inv.<chr>.vcf.gz` | LocalPCA on inversions |
| `20250729`/`filter-*` accessibility | `0_Data/accessibility/accessibility.pass.<chr>.vcf.gz` | `bcftools view -T` | `*.acc.*.vcf.gz` | all acc consumers |

Not in this folder: how `0_Data/zarr`, `zarr_v3`, `haplotypes/zarr` and `plinkfiles` were produced. Those are in other analysis folders (e.g., `3_PCA/1_Scripts/20261103_VCF_to_zarr_v3_allel2.ipynb`, `8_FROH_LD_decay/2_LD_decay/1_Scripts/vcf_to_zarr_chrom3.py`, `7_SelectionScans/1_IntraPops/1_Scripts/create_zarr_datasets.py`, `regenerate_population_zarr.py`). Their provenance was not traced further in this task.

`results/` (31 entries): phased per-chrom VCFs in whole panel (`ag1000g.phase2.ar1.phased.<chr>.vcf.gz`: 2L 580 MB, 2R 811 MB, 3L 498 MB, 3R 688 MB), renamed copies, `.samples.rename.txt`, `*.log`, and CMgam-filtered `*.vcf.filtered.vcf.gz` (2L 194 MB, 2R 271 MB, 3L 168 MB, 3R 232 MB). A `chromX` subfolder also exists.

## 3. 0_Data (SA/0_Data), per stage

Sizes from `ls -la` (du was too slow on the external drive).

### 3.1 bcf/  (produced: `Filter_bcf_for_LocalPCA`, original `...pass.biallelic.CMgam.<chr>.bcf` from biallelic phase-2 BCF, not in this tree)
- `ag1000g.phase2.ar1.pass.biallelic.CMgam.{2L,2R,3L,3R,X}.bcf` + `.csi`: 2L 15.1 GB, 2R 20.5 GB, 3L 13.4 GB, 3R 18.2 GB, X 7.5 GB. Total ~74 GB. Biallelic, CMgam (250) only.
- `bcf/maf/...CMgam.<chr>.maf01.bcf` + `.csi`: 2L 3.2 GB, 2R 4.5 GB, 3L 2.6 GB, 3R 3.7 GB, X 1.2 GB (~15 GB). MAF >= 1%.
- `bcf_and_index_directory.sh` (helper, indexes a dir).

### 3.2 vcf/  (subfolders)
- `vcf/biallelic/CMgam/`: `...pass.biallelic.CMgam.3L.vcf.gz` (11.4 GB, Nov 3 2025) + `.csi`, `...3R.vcf.gz` (15.4 GB) + `.tbi`. **Only 3L and 3R present** though notebooks create 2L, 2R, X too. `vcf/biallelic/` also has `inversions/` expected but absent.
- `vcf/biallelic_accessible/`, `vcf/multiallelic/`, `vcf/phased/`: **empty** (only `.DS_Store`). Notebooks in §2 expect:
  - `multiallelic/ag1000g.phase2.ar1.pass.<chr>.vcf.gz` (inputs) and `*.acc.<chr>.vcf.gz`, `*.maf01*`, `*.LDpruned*`, `*.vcf2npy_filtered.vcf.gz`.
  - `phased/`: nothing; the phased sets are in `1_Data_cleaning/results/`.

### 3.3 zarr/  (phase 1 + phase 2 zips, no unpacked stores)
- `ag1000g.phase1.ar3.pass.{2L,2R,3L,3R,X}.variants.zip` and `...calldata.GT.zip` (phase 1 AR3): ~0.3-0.9 GB each, ~3.2 GB total.
- `ag1000g.phase2.ar1.pass.{2L,2R,3L,3R,X}.variants.zip` (0.35-0.94 GB) and `...calldata.GT.zip` (0.2-0.7 GB): phase 2 whole panel (1142 samples). Total ~20 GB including phase 1.
- Chromosome-split (one zip per chrom per field). Not unpacked; the 17 entries are all zip. Consumers unpack or use `zarr` via `zarr_v3` copies below.

### 3.4 zarr_v3/  (produced: `3_PCA/1_Scripts/20261103_VCF_to_zarr_v3_allel2.ipynb`, dated Nov 3 2025-2026)
- `zarr_v3/biallelic/CMgam/ag1000g.phase2.ar1.pass.biallelic.CMgam.{3L,3R}.zarr/` only (`calldata/`, `variants/`, `zarr.json`). 2L, 2R, X missing. Zarr v3 format.

### 3.5 haplotypes/  (SHAPEIT phase 2, plus per-population zarr)
- `haplotypes/shapeit/`: `ag1000g.phase2.ar1.haplotypes.X.gz` (185 MB) and `ag1000g.phase2.ar1.samples.{2L,2R,3L,3R,X}.gz` (5 KB each). **Only the X haps file is present**; autosomal `haplotypes.<chr>.gz` are missing (they are the inputs of `convert-shapeit-to-vcf`).
- `haplotypes/zarr/`: per chromosome, per population (`Daiguene`, `Gado_Badzere`, `Mayos`) zarr stores for 2L, 2R, 3L, 3R, X: `ag1000g.phase2.ar1.haplotypes.<chr>.<pop>.zarr/` with `calldata/GT`, `variants/{ALT,POS,REF}`, `samples/`. Also zips `...haplotypes.<chr>.{calldata.GT,variants}.zip` (2L 315+18 MB, 2R 440+24 MB, 3L 275+16 MB, 3R 381+22 MB, X 120+9 MB) and `ag1000g.phase2.ar1.haplotypes.metadata.zip` (1 KB). Plus unpacked `ag1000g.phase2.ar1.haplotypes/` (all-pop store, empty `samples/`).
- `haplotypes/zarr/cache_xpehh/`: 15 xpehh cache files (`xpehh_cache_<chr>_<popA>_<popB>.h5`, e.g., `2L_Daiguene_Mayos`, `2L_Gado_Badzere_Daiguene`).
- Note `Gado_Badzere` (not Gado_Zembe) is the label in haplotype stores. Gado Zembe is the combined Gado Badzere + Zembe Borongo group (see §5).

### 3.6 plinkfiles/  (chrom 3 per population, produced in `9_Demography` and `4_ADMIXTURE` paths; source VCF named `...pass.chrom3.<pop>.acc.vcf.gz` in `vcf/multiallelic/`, which is now empty)
- `plink_{Daiguene,Gado_Zembe,Mayos}_chrom3_filtered.{ped,map,nosex,log}`.
- `.ped`: Daiguene 344 MB (86 indiv), Gado_Zembe 380 MB (95), Mayos 276 MB (69). `.map`: 1,000,000 SNPs each (thinned from 25.1 M by `--thin-count 1000000`, per log). `.nosex` line counts match sample counts. Logs: PLINK v1.9.0-b.8, `--recode`, `--allow-extra-chr`, 16 threads, MAC Studio paths, date Aug 27 2025.

### 3.7 GONE/  (demography, `9_Demography/1_Scripts/20250827_Gone.ipynb` and `20250901_GONE_*`)
- `GONE/chrom3_24cM/` contains 2163 files, 30-31 per population: `OUTPUT_plink_<pop>_chrom3_{1..30}`, `Output_Ne_plink_<pop>_chrom3_*`, `Output_d2_plink_<pop>_chrom3_*`, `outfileHWD_plink_<pop>_chrom3_*`. Each file ~11.5 KB. Pops: AOcol, BFcol, BFgam, CIcol, Daiguene, FRgam, GAgam, GHcol, GHgam, GM, GNcol, GNgam, GQgam, GW (31 files), Gado_Zembe, KE, Mayos, UGgam. Replicate runs (1-30) for GONE per population, chromosome 3, 24 cM segment setup.

### 3.8 ref/
- `Anopheles-gambiae-PEST_CHROMOSOMES_AgamP4.fa` (277 MB), `.fa.fai` (220 B), `.fa.flat` (273 MB), `.fa.gdx` (158 B). AgamP4 PEST reference. Consumers: `6_GeneticDiversity/1_Scripts/calculate_Pi_phase{1,2}.py`, `20251009_Diversity_multiallelic_analysis_phase2_AR1.ipynb`, `20250729_Diversity_multiallelic_analysis.ipynb`, `20251203_..._chrom3_free.ipynb`, `20250903_...phase1_AR3.ipynb`, `8_FunctionSelScans/README.md`.

### 3.9 accessibility/, hdf5/, temp_processing/
- `accessibility/`: **empty** (only `.DS_Store`). Required by every `-T accessibility.pass.<chr>.vcf.gz` step. Accessibility-masked consumers: `filter_vcf_by_accessibility.sh` (6_GeneticDiversity), `filter_vcf_for_ld.sh` (8_FROH_LD_decay), `gscanIntraPop.py`, `get_roh*.py`. `accessibility.h5` referenced by `7_SelectionScans/2_InterPops/1_Scripts/cameroon_selection_scan.py`. None present.
- `hdf5/`: **empty**. `temp_processing/`: **empty**.

## 4. Analysis consumers of each stage (grep under `1_Analyses`, excl. `results/`)

Counts exclude `results/` and `old/` directories; counts are files, not notebooks only.

| Stage | Consuming analyses (examples) |
|---|---|
| `vcf/biallelic/CMgam` (3L, 3R) | `3_PCA/1_Scripts/20250717_PCA_chrom3_biallelic.ipynb`, `220250717_Generate_biallelic_data_for_PCA.ipynb`, `20261103_PCA_chrom3_biallelic_allel2.ipynb`; `4_ADMIXTURE/1_Scripts/admixture.sh`, `20250721_Admixture.ipynb`; `5_DADI_Panmixia_test/1_Scripts/{run_easySFS.sh,panmixia_test_cameroon_pairwise.py,panmixia_test_daiguene_mayos_only.py,fs_from_data.ipynb}`; `6_GeneticDiversity/1_Scripts/{20260113_vcftools_fst_analysis.sh,20260105_Doubleton_sharing_AllPopulations.ipynb,filter_vcf_by_accessibility.sh}`; `7_SelectionScans/2_InterPops/...deprecated/20251204_Generate_biallelic_filtered_data_selection_scan.ipynb`; `8_FROH_LD_decay/2_LD_decay/1_Scripts/filter_vcf_for_ld.sh`; `11_BayPass/1_Scripts/01_prepare_baypass_input.py` |
| `bcf/maf/` (maf01, all 5 chr) and `bcf/` | `2_LocalPCA/1_Scripts/run1/Script_lostruct.sh` (+ `Script_lostruct_slurm.sh`, `20250716_PCA_inversions.ipynb`, `mds_coords_selection.ipynb`); `8_FROH_LD_decay/1_FROH/1_Scripts/roh_mhmm.ipynb`; `5_DADI/old/*` (legacy) |
| `zarr/` (phase 1 & 2 zips) | `10_Artwork/1_Scripts/Ag1000G_data.ipynb`; `3_PCA/1_Scripts/20250717_PCA_chrom3_biallelic.ipynb`; `6_GeneticDiversity/1_Scripts/{calculate_Pi_phase1.py,calculate_Pi_phase2.py,fst_analysis_simple.py,20250729_Diversity_multiallelic_analysis.ipynb,20251009_..._phase2_AR1.ipynb,20251203_..._chrom3_free.ipynb,20250903_..._phase1_AR3.ipynb,20260105_Fst_AllPopulations_sgkit.ipynb,20260105_Doubleton_sharing_AllPopulations.ipynb,doubleton_sharing_analysis.py}`; `8_FROH_LD_decay/1_FROH/1_Scripts/{run_roh_optimized.sh,get_roh*.py,20251215/20251216_Get_ROH_FROH*.ipynb}`; `8_FROH_LD_decay/2_LD_decay/1_Scripts/{vcf_to_zarr_chrom3.py,prepare_ld_dataset.sh,20251216_LD_decay_Cameroon.ipynb}` |
| `zarr_v3/biallelic/CMgam` (3L, 3R) | `3_PCA/1_Scripts/20261103_VCF_to_zarr_v3_allel2.ipynb` (writer), `20261103_PCA_chrom3_biallelic_allel2.ipynb` (reader) |
| `haplotypes/shapeit` (X only) | `7_SelectionScans/2_InterPops/1_Scripts/{extract_pop_from_haps.sh,extract_pop_from_haps_optimized.sh,run_rehh_shapeit_format.R,run_rehh_all_populations.sh}`; `7_SelectionScans/3_Rehh/...` |
| `haplotypes/zarr` (per pop) | `7_SelectionScans/1_IntraPops/1_Scripts/{regenerate_population_zarr.py,gscanIntraPop_multidata*.py,run_h12_fixed_snps_all.sh,run_intrapop_analysis.sh,Haplotype_data_preparation.ipynb}`; `7_SelectionScans/2_InterPops/1_Scripts/{compute_xpehh_scikit_allel.py,run_xpehh_scikit_allel_batch.sh,cameroon_selection_scan.py,run_fst_dxy_analysis.sh}` |
| `plinkfiles/` (chrom 3, per pop) | `4_ADMIXTURE/1_Scripts/{admixture.sh,20250721_Admixture.ipynb}`; `9_Demography/1_Scripts/20250827_Gone.ipynb` |
| `GONE/` | `9_Demography/1_Scripts/{20250827_Gone.ipynb,20250901_GONE_analysis_chrom3_free_regions_all_pops.ipynb,20250901GONE_artwork_all_pops.ipynb}` |
| `ref/` | `6_GeneticDiversity/1_Scripts/calculate_Pi_phase{1,2}.py` and 4 diversity notebooks; `8_FunctionSelScans/README.md` |
| `accessibility/` | all `filter_*accessibility*` steps above; `9_Demography` GONE notebooks; `popStructure/get_roh.py`, `gscanIntraPop.py` |

Notes: `Metadata/` is consumed by almost every analysis (see §5). `0_Data/zarr` appears in 40+ scripts, so it is the main shared phase-2 store.

## 5. Metadata (SA/Metadata)

### 5.1 File purpose

| File | Rows (data) | Header / format | Purpose | Status |
|---|---|---|---|---|
| `CMgam.csv` | 297 | `;`-sep, ox_code, src_code, population=CMgam, country, location, site, contributor, year, m_s, sex, n_sequences, mean_coverage, ebi_sample_acc, lat, lon | Raw CMgam (Cameroon) metadata from Ag1000G, 297 Cameroon samples | Source. Ag1000G `location`: Mayos 105, Daiguene 96, `Gado Badzere` 73, `Zembe Borongo` 23 |
| `apparentement_Cameroun.csv` | 47 | `;`-sep, Species, Sample_ID (`AN0008_C`), Population=CMS, Region (Mayos 36, Daiguene 10, Gado-Badzere 1) | Relatedness list (kinship). Used to exclude related samples | Input to select-individuals |
| `CMgam_filtered.csv` | 250 | same as CMgam.csv (mean_coverage now float `35.0`) | CMgam minus the 47 relatives. Location: Daiguene 86, Gado Badzere 72, Mayos 69, Zembe Borongo 23 | Output of select-individuals; used by filter-indv-phased-vcf, PCA (`20250717_PCA...`) |
| `included_samples.txt` | 250 | ox codes, one per line, last line no newline | The 250 CMgam kept. Used with `bcftools -S` | Core list for `bcftools view -S` (filter-biallelic, filter-indv-phased, select_inversions via filtered VCFs) |
| `daiguene_samples.txt` | 86 | ox codes | Daiguene pop, all in included | Consumed by `create_popfile_cameroon.py`, `cameroon_selection_scan.py`, GONE and DADI |
| `mayos_samples.txt` | 69 | ox codes | Mayos pop, all in included | same consumers as Daiguene |
| `gado_zembe_samples.txt` | 95 | ox codes | Gado Zembe pop = Gado Badzere 72 + Zembe Borongo 23. All in included. | Consumed by `cameroon_selection_scan.py` (label `Gado_zembe`), GONE, rehh |
| `ag1000g.samples.meta.csv` | 1142 | `;`-sep, full phase 2 AR1 panel | All phase-2 samples (CMgam 297, UGgam 112, BFgam 92, GW 91, AOcol 78, ...). Population codes, not site names | Phase-2 master table; CMgam population `CMgam` (297) |
| `samples.meta.txt` | 1142 | tab-sep, same columns as `ag1000g.samples.meta.csv`, identical ids | Same as above, tab-separated | Source for `create_filtered_metadata.py` |
| `ag1000g.samples.meta.for.diversity.csv` | 1142 | `;`-sep | Same 1142 ids but **Cameroon not filtered**: CMgam 297 relabelled `Mayos` 105, `Daiguene` 96, `Gado_Badzere` 96 (= Gado Badzere 73 + Zembe 23) | Used by ~15 notebooks ("for.diversity"); see inconsistency A |
| `samples.all.div.csv` | 1096 | `,`-sep, leading `index` column, trailing comma | Diversity sample list with population labels `Mayos` 70, `Daiguene` 86, `Gado_Badzere` 95, `UGgam` 112, ... Contains all 250 included CMgam (251 CMgam-labelled, see C) | Used by 20+ files (Pi, FST, doubleton, GONE, vcftools, `create_filtered_metadata.py`) |
| `ag1000g.samples.meta.with.index.tsv` | 1095 | tab-sep, `index` first | Phase-2 table without the 47 CMgam relatives; population labels `Daiguene` 86, `Mayos` 69, `Gado Badzere Zembe Borongo` 95, `UGgam` 112 | Used by `10_Artwork/Ag1000G_data.ipynb`, `8_FROH/.../Ag1000G_data.ipynb` |
| `samples.meta.filtered.txt` | 1134 | tab-sep | Output of `create_filtered_metadata.py` (Jan 16 2026): samples.meta.txt filtered to samples in samples.all.div.csv, relabeled `Gado Badzere`/`Zembe Borongo` -> `Gado_Badzere`. Labels: Mayos 105, Daiguene 94, `Gado Badzere` 90, ... | Used by `6_GeneticDiversity/.../doubleton_sharing_analysis.py`, `fst_analysis_simple.py`, `20260105_Doubleton_sharing_AllPopulations.ipynb`; **inconsistent (see B)** |
| `samples.meta.for.diversity.csv` | 250 | `,`-sep, columns `index,INDV,Gen_species,Sites` | Clean 250-row CMgam list with `Sites` = Daiguene 86, Mayos 69, `Gado Badzere / Zembe Borongo` 95 | Referenced by PCA and diversity notebooks (grep). INDV set == included (exact) |
| `samples.meta.phase1.ar3.txt` / `samples.meta.phase1.ar31.txt` | 765 (identical ids) | tab-sep, `sra_sample_accession`, phase-1 populations (CMS 275, UGS 103, BFS 81, BFM 69, ...) | Phase 1 AR3 metadata. CMS = Cameroon in phase 1 (275 samples, not the 250 phase-2 CMgam). ar31 is a copy | Used by `calculate_Pi_phase1.py`, `20250903_Diversity_..._phase1_AR3.ipynb`, `common_phase1_ar3.ipynb` |
| `Anopheles_gambiae.AgamP4.62.gff3` | n/a (30 MB) | GFF3 | AgamP4.62 gene annotation | Used by `2_LocalPCA/.../20250716_PCA_inversions.ipynb`, `8_FunctionSelScans/README.md` |
| `Amaya_Romero_etal_SUPPLEMENT_TABLES.xlsx` (5.7 MB), `ag1000g.samples.meta.xlsx - metadata_2L_Love_etal_2019.csv` (216 KB) | | | Supplementary tables from published studies (names only; not opened) | Not referenced by any script under 1_Analyses (grep checked) |

### 5.2 Overlaps and inconsistencies

A. **`ag1000g.samples.meta.for.diversity.csv` is not filtered.** Despite its name, it keeps all 297 CMgam samples (Mayos 105, Daiguene 96, Gado_Badzere 96), so it has 47 relatives that `CMgam_filtered` and `included_samples.txt` exclude. It is the 1142-row version of `ag1000g.samples.meta.csv` with population renamed. Consumers (~15 files) must apply their own filter or they silently include relatives. Needs a decision before moira reuses it.

B. **`samples.meta.filtered.txt` is not a clean subset of the 250.** It has 1134 rows and contains 242 of the 250 included CMgam samples. The 8 missing (`AN0024-C, AN0108-C, AN0109-C, AN0118-C, AN0119-C, AN0120-C, AN0228-C, AN0229-C`) are present in `samples.all.div.csv`, which contradicts the script (`create_filtered_metadata.py` builds it from `samples.all.div.csv` ids). Its Mayos count (105) and Daiguene (94) also differ from the 69/86 truth. The file is dated Jan 16 2026, after `samples.all.div.csv` (Aug 18 2025). The script also writes `samples.meta.ordered.txt`, which is not in the folder.

C. **`samples.all.div.csv` has 251 CMgam-labelled rows, not 250.** Labels: `Mayos` 70 (69 in included + `AN0180-C` not in included), `Daiguene` 86, `Gado_Badzere` 95 (Gado Badzere + Zembe Borongo, 72 + 23). So `AN0180-C` is a Mayos sample not in the 250 set. Verify which is correct.

D. **Population label conventions differ across files.**
   - `Mayos`, `Daiguene`: consistent across files.
   - `Gado Badzere` (space) in `CMgam.csv`, `CMgam_filtered.csv`, `samples.meta.filtered.txt`; `Gado_Badzere` (underscore) in `samples.all.div.csv`, `ag1000g.samples.meta.for.diversity.csv`, haplotypes zarr (`Gado_Badzere`), and `create_filtered_metadata.py` mapping.
   - `Gado_zembe` (cameroon_selection_scan.py), `Gado_Zembe` (plinkfiles, GONE, rehh, BayPass), `gado_zembe_samples.txt` file: all denote the Gado Badzere + Zembe Borongo group (95). The file name and plink/GONE labels say Gado_Zembe while haplotype stores say Gado_Badzere. **Same 95 samples, three names.**
   - `Zembe Borongo` is a location (23 samples) that `create_filtered_metadata.py` maps to `Gado_Badzere`. So `Gado_Badzere` alone = 72 in filtered, 95 with Zembe in `samples.all.div.csv`.
   - `with.index.tsv` uses `Gado Badzere Zembe Borongo` (95) as one label.
   - `samples.meta.for.diversity.csv` uses `Gado Badzere / Zembe Borongo` (95).
   - Recommend fixing one canonical label set (suggestion: population = `Daiguene`, `Mayos`, `Gado_Zembe` with `location` retained) before moira's rules key on it.

E. **Counts summary for CMgam** (ox_code sets):
   - 297 (`CMgam.csv`, `ag1000g.samples.meta.csv`, `samples.meta.txt`, `ag1000g.samples.meta.for.diversity.csv`)
   - 250 (`CMgam_filtered.csv`, `included_samples.txt`, `samples.meta.for.diversity.csv`, `ag1000g.samples.meta.with.index.tsv`, all sample-list `.txt` union)
   - 251 (`samples.all.div.csv` CMgam-labelled)
   - 242 (`samples.meta.filtered.txt` CMgam-labelled ids in the 250)
   - 47 excluded (`apparentement_Cameroun.csv` = 47 Sample_IDs; all 47 found in CMgam.csv).
   - `daiguene` 86 + `mayos` 69 + `gado_zembe` 95 = 250, disjoint and exactly equal to included.

F. **Haplotype sample sets.** Phase-2 shapeit samples files: 1164 individuals on 2L, 2R, 3L, 3R; 1099 on X. All 250 included are in autosomes; 213 included on X, which are exactly the 213 females (37 males absent on X, consistent with haploid X). The 1164 include 22 `AD*` ids (e.g., `AD0142-C`, `AD0231-C`) absent from `ag1000g.samples.meta.csv` (1142). Those 22 are not in any metadata table here; check whether they are a phase-2 extension.

G. **Phase 1 vs phase 2 labels.** Phase 1 `samples.meta.phase1.ar3.txt` uses `CMS` for Cameroon (275) and no CMgam code; phase-2 Cameroon is `CMgam`. Notebooks that merge phase 1 and phase 2 must map `CMS` -> `CMgam` (and check whether they exclude relatives).

H. Sample-name formats: VCF/haps use `AN0222-C` (ox_code with hyphen), apparentement uses `AN0008_C`. select-individuals replaces `_` with `-`. filter-indv-phased-vcf renames samples with `sample.split("_")[0]`. Ensure the ox_code convention is applied everywhere.

## 6. Data gaps (inputs missing from the tree)

Empty or missing inputs that current notebooks/scripts will fail on:
- `0_Data/accessibility/accessibility.pass.<chr>.vcf.gz` and `accessibility.h5`: missing (dir empty).
- `0_Data/vcf/multiallelic/ag1000g.phase2.ar1.pass.<chr>.vcf.gz`: missing (dir empty). Required for `filter-multiallelic-vcf*`, diversity notebooks, and `plinkfiles` source (`...chrom3.<pop>.acc.vcf.gz`).
- `0_Data/vcf/biallelic/ag1000g.phase2.ar1.pass.biallelic.<chr>.vcf.gz` (source for CMgam filter): not present (only CMgam 3L/3R output).
- `0_Data/vcf/phased/`: empty (phased VCFs are in `1_Data_cleaning/results/`).
- `0_Data/haplotypes/shapeit/ag1000g.phase2.ar1.haplotypes.<2L,2R,3L,3R>.gz`: missing (only X).
- `0_Data/vcf/biallelic/inversions/`, `biallelic_accessible/`, `hdf5/`, `temp_processing/`: empty.
- `Metadata/samples.meta.ordered.txt`: written by `create_filtered_metadata.py`, not present in Metadata/.
- `0_Data/vcf/biallelic/CMgam/` 2L, 2R, X VCFs and `zarr_v3` 2L, 2R, X: missing (only 3L, 3R).

## 7. Sizes (approx.)

- bcf (CMgam, biallelic, 5 chr): ~74 GB; bcf/maf01: ~15 GB.
- vcf/biallelic/CMgam: 3L 11.4 GB, 3R 15.4 GB.
- zarr zips (phase 1+2, whole panel): ~20 GB.
- zarr_v3 CMgam: 3L and 3R stores (size not measured).
- haplotypes zarr zips + stores: ~1.5 GB zips + per-pop stores (not measured separately); xpehh cache 15 `.h5` files.
- plinkfiles: 0.9 GB total (ped only) + logs.
- GONE: 2163 files, ~11.5 KB each (~25 MB).
- ref: ~550 MB (fa + flat).
- results/ phased: ~2.6 GB whole panel + ~1 GB CMgam filtered.

## 8. Items for moira design

1. Treat `Metadata/included_samples.txt` (250) as the single sample source of truth; regenerate `CMgam_filtered.csv`, `samples.meta.for.diversity.csv`, and the population lists (daiguene/mayos/gado_zembe) from it, not from `samples.all.div.csv` or `samples.meta.filtered.txt`.
2. Resolve inconsistency A (for.diversity is unfiltered) and B (samples.meta.filtered is off by 8).
3. Canonicalize population/label names (Gado_Zembe vs Gado_Badzere vs `Gado Badzere Zembe Borongo`).
4. Restore or declare inputs (accessibility, multiallelic/biallelic phase-2 VCFs, SHAPEIT autosomal haps) as pipeline roots; they are empty/missing now.
5. Record the `0_Data/` naming (`vcf/biallelic/CMgam/*.3L`, etc.) per chromosome. Only 3L/3R are complete for VCF and zarr_v3; bcf and haplotypes/zarr are complete for all 5 chromosomes.
