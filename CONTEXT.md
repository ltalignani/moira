# Moira

A local Snakemake pipeline that runs population-genomics analyses (structure, diversity, demographic history, selection) on any population dataset supplied as a VCF plus a sample metadata table.

## Language

**Analysis category**:
A thematic family of analyses that share inputs and a figure set: Structure, Diversity, Demography, Selection.
_Avoid_: module, workflow, step

**Analysis**:
One named method within a category (e.g. PCA, ADMIXTURE, GONE2, XP-EHH), realised as one or more rules.
_Avoid_: experiment, experimentation, notebook

**Legacy analysis**:
The existing exploratory folders under `SNP_analyses/1_Analyses/` (notebooks and scripts) that Moira replaces and validates against.
_Avoid_: old scripts, preliminary

**Canonical method**:
The single legacy script or notebook version chosen as the reference logic for an analysis when several redundant versions exist.
_Avoid_: latest version, final script

**Population group**:
A named set of samples derived from the user-supplied sample metadata table (e.g. by its population or location column), defined once in the dataset config and read by every rule.
_Avoid_: site, cohort, sample list

**Contrast**:
An ordered pair of population groups compared by an analysis, written A_vs_B; Moira runs all pairs of groups. A symmetric analysis (Fst) computes each pair once, as the contrast A_vs_B with A before B.
_Avoid_: comparison, pair

**Inversion**:
A chromosomal inversion declared in the dataset config as a region (name, chromosome, start, end, inclusive); read by inversion karyotyping and left out of BayPass's shared covariance set by default.
_Avoid_: inverted region, SV

**Karyotype**:
The arrangement a sample carries at one inversion, assigned by inversion karyotyping: one of three classes of PC1 inside the region (k-means, k=3), numbered by increasing PC1, 0 and 2 homozygous (named by their PC1 side, since PC1's sign does not say which carries the inversion), 1 heterozygous. The karyotype table holds one row per sample and inversion.
_Avoid_: genotype (of the inversion), cluster

**Sample metadata table**:
The user-supplied tab-separated table, in the format of `samples.meta.txt`, that lists every sample with its attributes (population, location, coordinates, sex...) and from which population groups are derived.
_Avoid_: sample list, metadata file

**Data stage**:
A representation of the genotype data (filtered bcf or vcf.gz, zarr, plink, per-group subset) that Moira derives from the user-supplied raw VCF for the analyses that need it.
_Avoid_: dataset, input format

**Dataset config**:
The user-supplied configuration of one dataset: raw VCF files, sample metadata table, genome and chromosome types, species parameters, enabled analyses and modules, filter profiles.
_Avoid_: settings, parameters file

**Optional module**:
An analysis or step that is off unless the dataset config enables it and supplies its inputs (inversion karyotyping, pong run alignment, selection annotation with its gene lists for the manual stage, phasing), or a layer started on its own beside the workflow (the MCP server through which Claude inspects and, when allowed, runs Moira).
_Avoid_: plugin, add-on

**AI report**:
An optional, clearly labelled draft text per analysis category, produced by a configured AI provider from aggregated result tables only (never sample identifiers, coordinates or individual metadata; group names as aliases unless allowed), with a provenance file; never an input to other analyses.
_Avoid_: AI analysis, auto-interpretation

**Raw VCF**:
The user-supplied genotype file from which Moira derives every data stage.
_Avoid_: input data, 0_Data

**Phased VCF**:
An optional user-supplied file of statistically phased genotypes (usually variants only), read only by the haplotype-based analyses; masks, groups and every other analysis still come from the raw VCF.
_Avoid_: haplotype file, phased data (unqualified)

**Phasing**:
The optional step in which Moira estimates haplotypes from the raw VCF itself, for the haplotype-based analyses only.
_Avoid_: phasing the dataset (the other analyses never read haplotypes)

**Phased stage**:
The data stage holding the haplotypes Moira's phasing estimated from the biallelic SNPs of the raw VCF, every group sample phased together; calls missing in the raw VCF stay missing. Unlike the phased VCF, Moira derives it.
_Avoid_: phased VCF (that name is kept for the user-supplied file)

**Genetic map**:
The genetic position (in centimorgans) along each chromosome, given by the user instead of a constant recombination rate; the phasing reads it, a constant rate is turned into a linear map.
_Avoid_: recombination map file, gmap (SHAPEIT5's own format name)

**Haplotype source**:
Where the haplotype-based analyses take their haplotypes from, decided once per run: the phased VCF or the phased stage (never both), else the raw VCF when it is declared phased, else none (those analyses are skipped).

**Validation**:
Comparing a Moira rule's output with a reference result the user supplies, by class: A deterministic (numeric tolerance, failure is a bug until explained), B stochastic (statistical agreement, warning only), C intentional divergence (documented in the divergences register, never a failure).
_Avoid_: test, sanity check

**Reference result**:
A trusted result of an earlier analysis (a legacy analysis or another tool) listed in the validation manifest and read in place, never copied.
_Avoid_: ground truth, legacy result

**Figure rule**:
A rule that draws the standalone figures of one analysis; figures are never composited across analyses.
_Avoid_: artwork, composite figure

**Dashboard**:
The single offline results page of a dataset run: run overview (with the haplotype source), input check, callable mask, then one section per analysis category holding an entry per enabled analysis (its figures, result tables, parameters used and divergences), which each analysis declares next to its outputs. A preparation step that ran (phasing) has its entry first in the section its registry entry names. Optional sources (validation report, AI drafts, benchmark summary) are shown when present.
_Avoid_: report (the AI report is a different thing), summary page

**Manual stage**:
A step that depends on an external web portal (DAVID, DIOPT, BioMart) and stays outside Snakemake; the pipeline only produces its input gene lists.
_Avoid_: automated enrichment

**Site frequency spectrum (SFS)**:
The counts of polymorphic sites by number of copies of an allele within a population group, after projection; folded (minor allele) unless the raw VCF names an ancestral allele, then unfolded (derived allele).
_Avoid_: allele frequency histogram, AFS

**Joint site frequency spectrum**:
The counts of polymorphic sites by number of copies of an allele in each of two population groups at once, after projection; folded on the minor allele of the two groups together. Compared with its panmictic expectation (the copies of each site shared out at random between the two groups) by the panmixia test.
_Avoid_: 2D SFS, two-population AFS

**Projection**:
Reducing every site of a population group to the same number of chromosomes, so that sites with missing genotypes keep their place in the site frequency spectrum.
_Avoid_: downsampling, subsampling

**Callable length (L)**:
The number of bases where a population group's genotypes can be trusted, within the analysed regions: the sequence length of spectrum-based demographic inference.
_Avoid_: genome size, sequence length (unqualified)

**Mutation rate**:
The species' mutation rate per site per generation, shared by every demographic analysis; never a rate per year.
_Avoid_: substitution rate, mu per year

**Block bootstrap**:
Replicates built by drawing contiguous genomic blocks of fixed physical size with replacement. GONE2's default uncertainty: each block becomes its own chromosome; the estimate is the median of independent runs on the full data, the interval the replicates' percentiles 2.5 and 97.5. Panmixia test: an interval on the observed statistic only, never its null.
_Avoid_: resampling, jackknife

**Independent runs**:
Repeated GONE2 runs on the same data, each with its own seed; in runs mode they give the estimate and its interval, in block bootstrap mode the Ne estimate only (the interval comes from the bootstrap replicates). The robustness statistic is always computed on them, never on bootstrap replicates.
_Avoid_: replicates (those are bootstrap replicates)

**Robustness statistic (G)**:
GONE2's per-generation power diagnostic G = n·√ϑ/Ne, read in three reliability classes: _low_ below 10 (the Ne estimate is unreliable), _minimal_ from 10 up to 100, _good_ from 100 on.
_Avoid_: confidence score, quality index

**Panmixia test**:
Whether two population groups behave as one randomly mating population: their joint site frequency spectrum is compared with its panmictic expectation, and the observed difference with the differences obtained after permuting the group labels of their individuals.
_Avoid_: dadi test, structure test

**Benchmark summary**:
The runtime and memory of every job so far, per rule, next to the threads and memory each rule asks for, written at the end of each run to retune the resource defaults (`resources.rules`).
_Avoid_: profiling report, resource report

**Run script**:
The single entry point a researcher starts on their own machine (Mac or Linux, never a cluster scheduler) to run Moira on one dataset: preflight checks, the run itself, then the end-of-run report.
_Avoid_: launcher, wrapper, submit script

**Preflight check**:
A check the run script makes before Snakemake starts, on what Moira's own config check cannot see (the workflow manager and conda, their environments, a leftover lock, the config files being there, an AI key); everything about the config and inputs is left to Moira's config check, through a dry run.
_Avoid_: input check (that is the check of the raw VCF and sample metadata, a step of the run), sanity check

**Metro map**:
The drawing of Moira as a transit map, in the README: one line per analysis category, a station per analysis, per data stage and per input, optional modules on dashed lines; it describes the pipeline, not one run.
_Avoid_: DAG, rule graph (Snakemake's graph of rules), workflow diagram

**Tool family**:
A group of tools sharing one conda environment (Python popgen, R popgen, command-line binaries).
_Avoid_: env, dependency set
