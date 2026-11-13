# Download multiallelic data and accessibility mask for validation

Status: closed (out of scope)
Type: wayfinder:task
Parent: ../MAP.md
Blocked by: none
Assignee:

## Question

Task (AFK once the user confirms disk space and scope): obtain from the public Ag1000G phase 2 AR1 release the data missing from SNP_analyses/0_Data for validating the Diversity category: multiallelic PASS VCFs (all arms), the accessibility masks (accessibility.pass.<chr>), and if needed X-arm haplotypes. Record sources, sizes, checksums and local paths in the resolution comment. Needs the user's confirmation of the download size before starting.

## Comments

Closed as out of scope (user, 2026-11-13): downloading public data to rebuild validation inputs is not part of this effort. The raw VCFs come from the upstream IFB pipeline and already contain all sites, so Moira derives its own callable mask (see the callable-mask ticket) and validation uses whatever reference results and inputs the user supplies.
