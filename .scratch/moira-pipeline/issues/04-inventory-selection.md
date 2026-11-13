# Inventory legacy Selection analyses

Status: closed
Type: wayfinder:research
Parent: ../MAP.md
Blocked by: none
Assignee:

## Question

For 7_SelectionScans (intra/inter-pop, rehh, scikit-allel XP-EHH, H12, diploSHIC, Fst/Dxy), 8_FunctionSelScans (snpEff, outlier extraction) and 11_BayPass (plus the gene-list inputs consumed by 12_DAVID / 13_Orthologs): list scripts, tools, inputs (phased haplotypes etc.), parameters, outputs, duplicated versions. Write to research/04-selection.md.

## Comments

Resolution: findings in research/04-selection.md. Key facts: intra-pop stats (pi, Tajima D, H12) via gscanIntraPop_multidata.py on Sanger haplotype zarr (H12 windows are 1000 SNPs, README says 10 kb); inter-pop Fst/Dxy/XP-EHH via scikit-allel scripts, latest XP-EHH = compute_xpehh_scikit_allel.py (MAF 0.05), rehh variants coexist; 8_FunctionSelScans scripts 01-04 take p99 outliers and run snpEff closest, but BayPass-derived outputs are absent; BayPass uses seed 42 but per-pop maf VCFs and most CMgam zarr inputs are missing; no producer script exists for the david_*_gene_list.txt files; ecology labels and BayPass contrast numbering disagree across READMEs.
