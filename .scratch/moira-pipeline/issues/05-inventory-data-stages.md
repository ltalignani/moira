# Inventory data stages and data cleaning

Status: closed
Type: wayfinder:research
Parent: ../MAP.md
Blocked by: none
Assignee:

## Question

Document 1_Data_cleaning and 0_Data (bcf, vcf phased/biallelic/multiallelic/biallelic_accessible, zarr, zarr_v3, plinkfiles, haplotypes, accessibility, GONE, ref) and Metadata: how each stage is produced, filters applied, which analysis consumes which stage, sample-list/metadata files and their overlaps, sizes. Write to research/05-data-stages.md.

## Comments

Resolution: findings in research/05-data-stages.md (research subagent). Key facts: 250 CMgam samples after relatedness filtering (297 before); bcf/ has all 5 arms (~74 GB), zarr_v3 and biallelic VCFs only 3L/3R; accessibility, vcf/phased, vcf/multiallelic, vcf/biallelic_accessible, hdf5 and temp_processing are empty, so many notebooks cannot run from this tree as-is; sample metadata files disagree (297/250/242/251) and the same group is labelled Gado_Zembe / Gado_Badzere / "Gado Badzere" / "Gado Badzere Zembe Borongo"; included_samples.txt is the best single sample source.
