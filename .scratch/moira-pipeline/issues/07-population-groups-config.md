# Population groups: shape of config/populations.yaml

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: 05
Assignee: loic (claimed by Claude session)

## Question

Which population groups exist (Daiguene, Mayos, Gado-Badzere/Zembe, CMgam, others), how are they defined (metadata column vs explicit sample lists), how do analyses needing pairs/subsets reference them, and how scattered legacy sample files are reconciled.

## Comments

Resolution (grilling with the user, 2026-11-13):
- Moira is generic: any population type and any species (Anopheles with inversions, Aedes without, porpoise...). Dataset-specific names (Gado_Zembe, dataset-specific labels, the 250-sample filter) are dataset config, not pipeline logic.
- Groups come from a user-supplied tab-separated sample metadata table in the format of samples.meta.txt. The only required column is the sample identifier, named `code` (replaces `ox_code`); it must match the sample names in the VCF. Everything else (population, location, coordinates, sex, ecology label...) is optional.
- The grouping column is a config parameter; groups are the distinct values of that column. An optional exclusion list in the dataset config (e.g. relatedness filter) removes samples before any analysis.
- Contrasts: all possible pairs of groups, always. (An explicit restriction was proposed as optional; the user answered "toutes les paires possibles".)
- Inversion karyotype groups are computed outputs of the pipeline, not static config; inversion analyses are an optional module.
- Inputs are a raw VCF plus reference and metadata; the first pipeline stages derive bcf, filtered vcf.gz, zarr, plink etc. as each analysis needs (see the VCF preparation ticket).
- Not decided here: minimum group size handling, multiple grouping columns at once.
