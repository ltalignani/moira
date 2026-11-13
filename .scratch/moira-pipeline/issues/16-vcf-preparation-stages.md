# VCF preparation stages and derived data

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: 07 (closed), 05 (closed)
Assignee: loic (claimed by Claude session)

## Question

The pipeline starts from a raw VCF; its first stages derive each representation the analyses need (biallelic/multiallelic, MAF and missingness filters, accessibility masking, LD pruning, bcf, filtered vcf.gz, zarr, plink, per-group subsets, phased haplotypes). Decide: the raw-input contract (one VCF per chromosome or single file, phased or not, bgzip/index), the list of derived stages and which analysis consumes which, filter parameters as config with defaults, how derived stages are named and cached, and where the Cameroon validation dataset's raw VCF comes from (the 0_Data bcf is already filtered biallelic CMgam; the phase-2 phased VCFs are partly missing).

## Comments

Resolution (grilling with the user, 2026-11-13):
- Input contract: config lists the raw VCF/BCF files (one file, or a list/glob per chromosome); bgzip required, Moira creates the index if missing; the user declares `phased: true/false`; VCF sample names must match the `code` column of the sample metadata table.
- Phasing: Moira does not phase. Haplotype-based analyses (XP-EHH, H12, rehh) require a user-declared phased VCF and are skipped with a clear message otherwise. Revisit when SHAPEIT5 has an ARM port.
- Derived stages, per chromosome: (1) sample subset (metadata minus exclusion list); (2) biallelic SNPs + PASS filter, always; (3) accessibility mask, optional; (4) missingness and MAF filters; (5) LD pruning; (6) formats on demand: bcf+csi, vcf.gz+tbi, zarr, plink; (7) per-group subsets; plus a multiallelic + mask stage for pi/theta. Without a mask, pi uses the chromosome length and emits a warning. Formats are produced when an analysis needs them, not all systematically.
- Filter parameters: named profiles in config (e.g. pca, admixture, localpca), each analysis points to a profile; defaults come from the methods retained in the canonical-method tickets, user-overridable; the Cameroon validation dataset uses the legacy values.
- Source of raw VCFs: in real use, the raw VCFs come from an upstream pipeline installed on the IFB cluster; Moira is the local downstream step. For the Cameroon validation: existing biallelic PASS BCFs (250 samples, 5 arms) for structure and demography, plus a download task for the multiallelic data and accessibility mask to validate diversity.
