# VCF preparation stages and derived data

Status: open
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: 07 (closed), 05 (closed)
Assignee:

## Question

The pipeline starts from a raw VCF; its first stages derive each representation the analyses need (biallelic/multiallelic, MAF and missingness filters, accessibility masking, LD pruning, bcf, filtered vcf.gz, zarr, plink, per-group subsets, phased haplotypes). Decide: the raw-input contract (one VCF per chromosome or single file, phased or not, bgzip/index), the list of derived stages and which analysis consumes which, filter parameters as config with defaults, how derived stages are named and cached, and where the Cameroon validation dataset's raw VCF comes from (the 0_Data bcf is already filtered biallelic CMgam; the phase-2 phased VCFs are partly missing).
