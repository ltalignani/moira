# Compatibility with the upstream IFB pipeline output

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: none
Assignee: loic (claimed by Claude session)

## Question

The raw VCFs come from an upstream pipeline installed on the IFB cluster. Decide how Moira's input contract meets it: what the VCF contains (variants only or all sites, multiallelic records, INFO and FORMAT fields, filter flags), how invariant-site information and the accessibility mask are obtained, sample naming, per-chromosome versus single file, how files travel from the cluster to the local machine, and whether Moira should validate the VCF on entry.

## Comments

Resolution (grilling with the user, 2026-11-13; all five proposals accepted, with one fact from the user on Q1):
- Upstream VCF content: the IFB pipeline VCFs contain all sites (variants and invariants); the user notes that variants-only VCFs can be a handicap for some analyses. Moira still accepts both, declared by `vcf.sites: variants | all` in config; the main case is `all`, from which Moira can derive a callable-site mask (minimum depth and minimum called fraction in config) without a separate accessibility file; with `variants`, a BED mask is needed or the chromosome-length warning applies. The derivation rules are a follow-up ticket.
- Genotype-level filters: optional config (`prep.min_gq`, `prep.min_dp`, genotypes set to missing with bcftools +setGT), off by default; Moira neither assumes upstream filtering nor filters without being asked.
- Sample names: optional rename table (two-column TSV: VCF name, `code`) or regular expression (`samples.strip_regex`); the input check reports unmatched names.
- Transfer: Moira never connects to the cluster; the user copies the VCFs, reference and GFF3 (for example with rsync, command documented in the README) to local paths declared in config; an optional checksum manifest (`inputs.md5`) is verified at startup when present.
- Input check: an initial rule verifies the index, contig names and lengths against the reference .fai, that all samples to analyse are in the VCF, diploid ploidy, consistency with the declared `phased` (the `|` separator), and flags `*` alleles and indels (those sites are dropped); it writes a report (site, sample and multiallelic counts) and fails fast with a clear message before any computation.
