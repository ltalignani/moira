# Species-agnostic configuration and optional modules

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: 07 (closed)
Assignee: loic (claimed by Claude session)

## Question

Decide how species/genome specifics are configured so Anopheles (inversions), Aedes (none) and porpoise (different karyotype, no accessibility mask) all work: chromosome list and names, sex chromosomes/ploidy, autosome-only analyses, mutation rate and recombination rate or map (needed by GONE and dadi), generation time, accessibility mask optional, snpEff database optional, and which analyses are optional modules (inversion karyotyping, selection annotation, DAVID/ortholog gene lists).

## Comments

Resolution (grilling with the user, 2026-11-13; all six proposals accepted):
- Genome: a `genome:` block with the reference FASTA (indexed) and the chromosome list, each with a type (autosome, X, Y, mitochondrion, excluded). Analyses run on autosomes by default; sex chromosomes are excluded until a dedicated module exists (their ploidy depends on individual sex). Cameroon dataset: 2L, 2R, 3L, 3R autosomes, X excluded at first.
- Species parameters: a `species:` block with `mutation_rate`, `recombination_rate` (constant cM/Mb or a genetic map file) and `generation_time`; no defaults; required only by analyses that use them; config validation fails clearly when an enabled analysis lacks one.
- Analyses and modules: the user lists the wanted analyses explicitly (`analyses: [...]`); optional modules (inversions, selection annotation, gene-list export for the manual DAVID stage) are enabled the same way. An inversion is declared as a region (name, chromosome, start, end, e.g. 2La, 2Rb); with none declared, karyotyping is absent.
- Annotation: GFF3 supplied (optional, needed only by the annotation module); Moira builds the snpEff database itself.
- Config validation: a schema validated by Snakemake before any run, checking required fields, types and analysis-to-parameter dependencies.
- Ploidy: diploid organisms only; haploid and polyploid genomes are out of scope.
