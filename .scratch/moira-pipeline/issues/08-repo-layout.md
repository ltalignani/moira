# Repo layout and rule conventions for Moira

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: none (05, 06, 16, 17 closed)
Assignee: loic (claimed by Claude session)

## Question

Directory layout, Snakefile/rules split by analysis category, config schema, results directory naming, per-chromosome scatter-gather convention, how data paths to SNP_analyses/0_Data are configured, naming of rules/outputs.

## Comments

Resolution (grilling with the user, 2026-11-13; all six proposals accepted):
- Layout: standard Snakemake workflow layout (workflow/Snakefile, workflow/rules/*.smk, workflow/envs/, workflow/scripts/, workflow/schemas/, config/). One rules file per category (prep, structure, diversity, demography, selection); figure rules live with their analysis; rule names `<category>_<analysis>_<step>`.
- Scripts only (Python/R via `script:`); notebooks stay outside the pipeline, and the logic of each canonical method is extracted into scripts; no hard-coded absolute paths.
- One dataset per run, named in config (`dataset: ...`); results under results/<dataset>/<category>/<analysis>/.
- Data and results outside the repo: `paths: {results_dir, resources_dir, tmp_dir}` configurable, machine-specific values in config/local.yaml (gitignored); the dataset config config/datasets/<name>.yaml is versioned.
- Wildcards `{chrom}` (autosomes), `{group}`, `{contrast}` (A_vs_B, all pairs); scatter by chromosome, gather only for genome-wide figures; every rule declares threads and mem_mb; logs/<rule>/ and benchmarks/ for every rule.
- Entry point: Snakemake profile workflow/profiles/local/config.yaml (28 cores, use-conda) and one documented command `snakemake --profile workflow/profiles/local --configfile config/datasets/<name>.yaml --configfile config/local.yaml`; no Makefile or wrapper.
