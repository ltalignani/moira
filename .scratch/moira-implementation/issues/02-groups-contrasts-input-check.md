# 02: Groups, contrasts and input check

**What to build:** From the sample metadata table (identifier column `code`, grouping column from config) the workflow derives population groups after exclusions, all pairwise contrasts and the minimum-group-size rule, applies optional sample renaming (table or regular expression), and runs an input check on the raw VCF that fails fast and writes a report.

**Blocked by:** 01 Scaffold, config schema and synthetic dataset

**Status:** ready-for-agent

- [ ] Groups equal the distinct values of the configured column after exclusion-list removal
- [ ] Every ordered pair of groups becomes a contrast named A_vs_B
- [ ] Groups below the minimum size (default 8) are marked skipped for the tests that need it, with a message
- [ ] The input check verifies index, contig names and lengths against the reference index, sample presence, diploid ploidy and consistency with declared phasing, flags spanning alleles and indels, verifies an optional checksum manifest, and writes a report of site, sample and multiallelic counts
- [ ] Unmatched sample names are reported, and a deliberately broken synthetic input makes the check fail with a clear message
