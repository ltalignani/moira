# Conda environments per tool family

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: none (06, 09, 10, 11, 12 closed)
Assignee: loic (claimed by Claude session)

## Question

Given the canonical methods and the toolchain audit, define the environment files (python popgen with scikit-allel 2.1rc, R popgen, CLI tools incl. GONE2/ADMIXTURE/BayPass), pinned versions, and gaps with no osx-arm64 build.

## Comments

Resolution (grilling with the user, 2026-11-13; all four proposals accepted):
- Environments via the `conda:` directive, plus Snakemake in its own env (moira-snakemake, 9.27.1): `python-popgen` (scikit-allel2, zarr, numpy, dask, pandas, scipy, matplotlib, seaborn), `r-lostruct` (R and lostruct, LocalPCA only), `cli-genomics` (bcftools, htslib, plink 1.9, plink2, vcftools, snpEff/Java, BayPass 3.1). GONE2 (not packaged) and ADMIXTURE (osx-64 only, Rosetta) are external binaries whose paths are declared in config (`tools: {gone2: ..., admixture: ...}`) and checked at startup. Conda with the default libmamba solver; mamba not needed.
- Exact version pins taken from the working setup: Python 3.14, zarr 3.4.2, numpy 2.5.4, dask 2026.8.0, pandas 3.1.0, scipy 1.18.1, matplotlib 3.11.2. scikit-allel2 installed by pip from PyPI in the conda env, pinned to 2.0.0 (the version of the 2026 notebooks, safe for validation); moving to 2.1.0 is a dedicated change once published and tested, with a note in the repo history.
- Removed dependencies (not in default envs): rehh, dadi, easySFS, sgkit, plotly, kaleido (static figures with matplotlib/seaborn only; the block bootstrap is reimplemented with scikit-allel2). pong lives in a separate optional environment created only when its module is enabled.
- lostruct: installed from GitHub by an initialisation rule at a pinned commit into the r-lostruct R library, with a marker file to avoid reinstalling; the exact commit is recorded at implementation time.
