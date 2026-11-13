# Audit local toolchain and install Snakemake

Status: closed
Type: wayfinder:task
Parent: ../MAP.md
Blocked by: none
Assignee: loic (claimed by Claude session)

## Question

AFK task. Check which of snakemake, mamba/conda, bcftools, plink/plink2, vcftools, admixture, GONE2, shapeit, BayPass, snpEff, R(rehh, lostruct), easySFS/dadi, scikit-allel 2.1rc are installed locally (macOS arm64) and whether each has an arm64/osx conda build. Install snakemake if absent. Record versions and gaps in the resolution comment.

## Comments

Resolution (audit on macOS arm64, 2026-11-13):
- Installed: conda env `moira-snakemake` with Snakemake 9.27.1 (conda-forge/bioconda). mamba is not installed (available on conda-forge 2.10.0).
- Present and native arm64: bcftools (/usr/local/bin), plink 1.9 (miniconda), plink2 (/usr/local/bin), vcftools, snpEff, tabix/bgzip, GONE2 v2.0 (Jul 2026) at /Users/loic/GONE2/gone2 (CLI flags), Rscript 4.5.1 with rehh 3.2.3, data.table, optparse.
- Present elsewhere: samtools only in its own conda env.
- Missing locally but available as native osx-arm64 conda packages: BayPass 3.1 (bioconda), dadi 2.4.3, zarr 3.4.2, scikit-allel 1.3.13 (conda-forge).
- Missing and NOT available as osx-arm64 conda builds: ADMIXTURE 1.3.0 (bioconda osx-64 only, runs under Rosetta), SHAPEIT5 5.1.1 (osx-64 only), SHAPEIT4 (none), easySFS (not packaged, GitHub script), R lostruct (GitHub install, not in conda).
- scikit-allel 2.x: not on PyPI or conda (latest 1.3.13). The 2026 notebooks use a local source checkout /Users/loic/scikit-allel-master (2.0.0.dev0); the venv named venv_allel2 was not found. A pinned git commit or wheel is needed for reproducible envs.
- System Python 3.14 has no allel, zarr or dadi.

Correction (user, 2026-11-13): scikit-allel 2.x is the PyPI package `scikit-allel2` (https://pypi.org/project/scikit-allel2/), versions 2.0.0, 2.1.0rc1 (pre-release) available; the user will publish 2.1 final. The existing venv is /Users/loic/research/project/Ag1000gCM_PopGen/venv_allel2 (scikit-allel2 2.0.0, zarr 3.4.2, numpy 2.5.4, dask 2026.8.0; Python module name differs from `allel`). The env ticket can pin `scikit-allel2` from PyPI via pip in the conda env, no local checkout needed; the earlier "only a local checkout" gap is wrong.
