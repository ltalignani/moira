# Moirai

In the old Greek telling, the Moirai gathered around every life: Clotho spun its thread, Lachesis measured its course, and Atropos, with quiet hands, cut it at last. Across generations, populations tell a wider, less solitary story. Their threads mingle through migration, fork beneath the pressure of selection, fray in the narrow neck of a bottleneck, and carry old mutations forward like memories no single ancestor could keep. This pipeline follows those strands through time, tracing how chance and inheritance shape the living tapestry of a population—while the Fates, perhaps, look on from the loom.

# Moira

A local Snakemake pipeline for population genomics (structure, diversity,
demographic history, selection) on any species and set of populations, from a
raw all-sites VCF plus a sample metadata table. See `CONTEXT.md` for the
vocabulary and `.scratch/moira-pipeline/PRD.md` for the full specification.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/moira_metro_map_dark.png">
  <img alt="Metro map of Moira: preparation, then one line per analysis category (structure, diversity, demography, selection) to the dashboard" src="docs/images/moira_metro_map_light.png">
</picture>

Each numbered section is a step; each coloured line is an analysis category,
dashed where it serves the optional modules, and the optional inputs (phased VCF,
genetic map, annotation, inversions) sit in the section that reads them. Along a
line, stations are the analyses of that category in a row, not a chain: each
starts from the data stages. The real dependencies between analyses are: phasing
(or a phased VCF) to H12 and XP-EHH, through the phased stage; H12, XP-EHH and
BayPass to the outlier genes; ADMIXTURE to pong. The AI report, the validation
report and the benchmark summary are not drawn. Source: `docs/images/moira_metro_map.mmd`; regenerate the
images with `docs/images/render_metro_map.sh` (nf-metro, environment in
`docs/images/nf-metro.yaml`).

## Run

Create the Snakemake environment once (`conda env create -f
workflow/envs/snakemake.yaml`, named `moira-snakemake`), then run a dataset with
the run script, from the folder the config's relative paths start from:

```
./run_moira.sh config/<dataset>.yaml              # add --dry-run to only check
./run_moira.sh config/<dataset>.yaml --target validate
./run_moira.sh config/<dataset>.yaml -- --forcerun structure_pca_run
```

It checks the machine first (Snakemake 9 or later, conda, whether the tool
families' conda environments are built, a leftover lock, the AI key when
`ai_report` is enabled, graphviz), then runs a dry run as the config check and
stops on its error. Otherwise it runs Snakemake with the local profile on all
logical cores and 90% of the RAM (`--cores`, `--mem-mb` to change), adding
`config/local.yaml` when it exists; on macOS the machine is kept awake during the
run. Snakemake runs with no conda environment active (base included), so that each
job's environment comes first in the PATH and its tools are not shadowed by others
earlier in the PATH (pyenv, VS Code's interpreter, /usr/local/bin). It never removes a lock by itself: `--unlock` removes a leftover one, never
one of a run still going. `--create-envs` only builds the conda environments. The
end-of-run report gives the duration, the outcome (with each failed job and its
log), the dashboard, benchmark summary and validation report, the run's
warnings, and the rule graph when graphviz is installed. Everything it prints is
also in `results/<dataset>/logs/run_<time>.log`. The script does not detach from
the terminal: for long runs, start it in `tmux` or `screen` (or with `nohup`).
`./run_moira.sh --help` lists the options. It needs bash 4.4 or later (on macOS,
`brew install bash`; the system's `/bin/bash` is 3.2).

Snakemake can also be run directly:

```
snakemake --snakefile workflow/Snakefile --profile profiles/local \
    --configfile config/<dataset>.yaml config/local.yaml
```

Add `--dry-run` to check the config and see what would run. The config is
validated (schema, analysis requirements, external binaries) before any job.
Use `config/dataset.example.yaml` and `config/local.example.yaml` as starting
points; `config/local.yaml` is untracked and holds machine-specific values.
ADMIXTURE needs no binary: without `tools.admixture`, its runs use OpenADMIXTURE
from bioconda (ADMIXTURE 1.3-compatible, native on Apple Silicon, also on
linux-64), installed by Snakemake in its own conda environment
(`workflow/envs/openadmixture.yaml`). Set `tools.admixture` only to run another
binary, such as ADMIXTURE 1.3.
API keys never go in a config (environment variables only).
A statistically phased VCF made outside Moira (variants only, one file per
chromosome is fine) can be given as `input.phased_vcf`: only the haplotype-based
analyses (H12, XP-EHH) read it, at the raw VCF's biallelic PASS SNPs with the
same alleles; everything else still comes from the raw VCF.
Moira can instead phase the raw VCF itself with SHAPEIT5 phase_common (optional
module `phasing`, binary in `tools.shapeit5`, at least 50 samples): every group
sample together, one run per chromosome, giving the phased stage those analyses
read. The two are refused together. Its genetic map is linear from a constant
`species.recombination_rate`, or read from a file in Moira's format
(`recombination_rate: {map: path}`, tab-separated `chrom pos cM`, see the config
example).
Its run summary (`prep/phasing/summary.tsv`, one row per chromosome) is the
first entry of the dashboard's Selection section, and the dashboard names the
haplotype source in its overview and on every haplotype-based analysis.
With a reference phase (trios, known haplotypes), a validation manifest entry
`{analysis: phasing, class: B, kind: switch_error, reference: phase.vcf.gz}`
adds the switch error rate of the phased stage per chromosome to
`validation/report.tsv` (shared samples and sites only; never a failure).
Inversions declared as regions (`inversions`: name, chrom, start, end) can be
karyotyped by the optional module `karyotyping`: a PCA inside each region, then
PC1 split in three classes by k-means (k=3), with no threshold set by hand. The
per-sample table (`structure/karyotyping/karyotypes.tsv`) names the two
homozygous classes by their PC1 side, since PC1's sign does not say which one
carries the inversion.
`species.mutation_rate` is per site per generation (never per year), shared by
GONE2 and Stairway Plot 2; a value outside 1e-10 to 1e-7 draws a warning.

Each run also writes `results/<dataset>/dashboard.html`: one self-contained page
(viewable offline, no network request) with the run overview, the input check,
the callable-mask summary, then every enabled analysis with its figures, result
tables (large ones previewed and linked), parameters used and the entries of
the divergences register that concern it. It may hold sample identifiers: keep
it local. `dashboard: false` turns it off. An analysis appears in it by
declaring its section with `dashboard_entry(...)` next to its targets.

## Resources and benchmark summary

Every rule declares its threads and memory and writes a benchmark of each job
under `results/<dataset>/benchmarks/`. At the end of each run, failed or not,
`results/<dataset>/benchmark_summary.tsv` gathers them per rule: jobs, runtime
(total, median, max), the largest memory used (`max_rss_mb`; jobs too short to be
sampled have none, counted in `rss_measured`), CPU time and load, next to the
threads and first-attempt memory the rule asks for. The dashboard shows it from
the next run. To retune a rule, set it in the config without editing the rule:

```yaml
resources:
  rules:
    structure_pca_run: {threads: 2, mem_mb: 16000}
```

The local profile gives each job 5 attempts (4 retries); memory grows with each
attempt (the first attempt's value times the attempt number), so a job that fails
for lack of memory is retried with more. Snakemake cannot tell a lack of memory
from another failure: any failed job is retried. GONE2, ADMIXTURE and Stairway
Plot runs set their own `retries` (default 4, at most 4). Snakemake writes no
benchmark for a failed attempt, so the summary shows a retried job's successful
attempt only; a job that ran out of memory is found in its log.

## AI report

The optional module `ai_report` asks an AI provider for a draft text per
analysis category (structure, diversity, demography, selection), from aggregated
tables only. Set `ai.provider` (`anthropic`, or `albert` with `ai.model` and
`ai.base_url`, an OpenAI-compatible service) and put the key in the environment,
`ANTHROPIC_API_KEY` or `ALBERT_API_KEY`, never in the config; it is sent over
https only. Without a key the module is disabled with a warning and the rest of
the run goes on.

What is sent: the result tables the category's analyses show in the dashboard,
minus any table holding a sample identifier (in a cell, a column name or its
file name), coordinates or a column of the sample metadata table (other than the
grouping column); tables longer than `ai.max_table_rows` are reduced to a
per-column summary; parameters that name files or samples, and notes that name
samples, are left out; group names become `group1`, `group2`... unless
`ai.send_group_names: true`. The exact request is saved in
`ai_report/<category>.request.json`, and `ai.dry_run: true` stops there: each
request is written and printed, nothing is sent, no key is needed.

Each draft (`ai_report/<category>.md`) is marked AI-generated and comes with
`ai_report/<category>.provenance.json` (provider, model, prompt version, input
hash, timestamp). It is never an input to an analysis; the dashboard shows it,
labelled, with its provenance (from the next run when the page was built before
it, like the validation report). A request already answered is answered again
from a cache in the scratch directory, so a rerun calls the provider only when
what would be sent changes; `ai.regenerate: true` asks again. `ai.max_calls`
caps the drafts of a run (categories in report order), `ai.max_output_tokens`
the length of each (a draft cut at that length fails rather than being kept).

## MCP server

`workflow/scripts/moira_mcp.py` is an MCP server (stdio) through which Claude can
inspect Moira for one dataset: validate the config, dry-run a target, list the
analyses and their state, list and read the logs, read the validation report.
It needs the MCP Python SDK in the Snakemake environment (included in
`workflow/envs/snakemake.yaml`). Register it in Claude Code from
the directory you run Moira in, with the dataset's config files:

```
claude mcp add moira -- /path/to/envs/moira-snakemake/bin/python \
    /path/to/moira/workflow/scripts/moira_mcp.py \
    --configfile config/<dataset>.yaml config/local.yaml
```

The config files are fixed at launch: Claude can neither pick others nor edit
them. The server is read-only unless the dataset config sets
`control.allow_run: true`; Claude can then start a run of `all`, `validate`,
`dashboard` or a file under results/<dataset> (in the background, one at a time,
on at most `control.max_cores` cores, default 1, with the local profile, and
only while the config files have no problem) and follow it with `run_status`.
There is no shell access, no forced rerun and no deletion of finished results
(Snakemake itself removes the incomplete outputs of a failed job, as in any
run). A second run on the same dataset started elsewhere is refused by
Snakemake's directory lock. Every call, including a malformed one, is logged to
results/<dataset>/logs/mcp/calls.jsonl. To look up genes around a selection
signal, a snpEff agent skill can be used alongside it, on the snpEff database
the selection annotation module builds in scratch.

## Synthetic dataset and tests

A small seeded synthetic dataset (3 groups x 10 diploids, 3 chromosomes,
phased, with a depth layer) is generated on demand and never committed:

```
python -m moira.synthetic --out synthetic/ [--seed 1] [--chrom-length 5000000]
```
(with `PYTHONPATH=workflow/lib`). Tests (pytest, in the `moira-test` conda env
defined by `workflow/envs/test.yaml`; set `MOIRA_SNAKEMAKE` if `snakemake` is
not on the PATH):

```
pytest tests
```

The local PCA tests need R with data.table and RSpectra, and network access
once to install lostruct into `tests/.data/R` (untracked, reused afterwards).

The ADMIXTURE tests use a stand-in binary (`tests/bin/fake_admixture`). To also
run ADMIXTURE end to end with a real ADMIXTURE-compatible binary (ADMIXTURE 1.3,
or `openadmixture`), name it in `MOIRA_ADMIXTURE`, for instance the one in the
OpenADMIXTURE environment Snakemake created under `.snakemake/conda`:

```
MOIRA_ADMIXTURE=$(ls .snakemake/conda/*/bin/openadmixture | head -1) pytest tests/test_admixture_real.py
```

The GONE2 tests use a stand-in binary (`tests/bin/fake_gone2`). To also run
GONE2 end to end with the real binary (on its own simulated dataset, since GONE2
needs chromosomes of at least 20 cM), name it in `MOIRA_GONE2`:

```
MOIRA_GONE2=/path/to/gone2 pytest tests/test_gone2_real.py
```

The phasing tests use a stand-in for SHAPEIT5 phase_common
(`tests/bin/fake_shapeit5`, random phase). To also check the real binary (switch
error against the simulated haplotypes, and that one thread with the same seed
reproduces the phased stage), name it in `MOIRA_SHAPEIT5`:

```
MOIRA_SHAPEIT5=/path/to/shapeit/phase_common/bin/phase_common pytest tests/test_phasing_real.py
```

Each GONE2 run (and each bootstrap replicate) is its own job using
`params.gone2.threads` threads, so the number of runs in parallel is the cores given
to Snakemake divided by that (28 cores and 4 threads: 7 runs at once). The default
block bootstrap runs 100 replicates plus 10 independent runs per group.

The Stairway Plot 2 tests run the real Java classes (Java on the PATH) and take
the pinned archive from a local copy of the Stairway Plot 2 repository, named in
`MOIRA_STAIRWAY`; they are skipped otherwise:

```
MOIRA_STAIRWAY=/path/to/stairway-plot-v2 pytest tests/test_stairway_workflow.py
```

The AI report tests answer through a local fake provider and never call a real
API. One live test is excluded by default; it makes one small call with
`MOIRA_AI_LIVE=1` and `ANTHROPIC_API_KEY` (or `ALBERT_API_KEY` with
`MOIRA_ALBERT_MODEL` and `MOIRA_ALBERT_BASE_URL`):

```
MOIRA_AI_LIVE=1 pytest tests/test_ai_report_live.py
```

Each Stairway Plot training call (input x number of breakpoints) is its own
single-threaded job: 800 per group by default (200 inputs, 4 numbers of breakpoints),
each a fraction of a second to a few minutes depending on n.

The BayPass tests run the real binary (BayPass 3.1) named in `MOIRA_BAYPASS`, with
a shortened MCMC; they are skipped otherwise:

```
MOIRA_BAYPASS=/path/to/g_baypass pytest tests/test_baypass_workflow.py
```

BayPass estimates one Omega matrix (one job), then runs each slice of
`params.baypass.snps_per_job` SNPs as its own job of `params.baypass.threads`
threads with Omega fixed.

The selection annotation module (`selection_annotation` in `analyses`, with
`input.annotation` a GFF3) builds a snpEff database from the GFF3 and the reference,
annotates the outliers of H12, XP-EHH and BayPass with their nearest genes and
writes the gene lists of the manual enrichment step to
results/<dataset>/selection/gene_lists. Its tests need snpEff on the PATH (in the
test environment) and, for the three-method run, `MOIRA_BAYPASS`:

```
MOIRA_BAYPASS=/path/to/g_baypass pytest tests/test_selection_annotation_workflow.py
```

The panmixia test runs, per pair of groups, one job for the observed labelling and
its block bootstrap plus one job per `params.panmixia.permutations_per_job`
permutations: 11 jobs per pair by default (1000 permutations in shares of 100).
A permutation job projects every site once per permutation, so its run time grows
with the number of sites times `permutations_per_job`; lower that to spread a large
dataset over more jobs.

The optional pong module (`pong` in `analyses`, with `admixture`) needs pong, which
requires numpy < 2: the workflow runs it in its own conda environment, and its
test builds a virtual environment once into `tests/.data/pong` (network access
the first time). pong is run headless; to browse its interactive page, run it
again on the inputs Moira wrote (results/<dataset>/structure/admixture/pong/inputs),
for instance from the pong conda environment Snakemake created under `.snakemake/conda`:

```
pong -m filemap.txt -i ind2pop.txt -n pop_names.txt -o pong_page -f -g
```
