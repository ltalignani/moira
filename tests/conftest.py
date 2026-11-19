"""Shared fixtures. Tests observe Moira through its public seams only:
the Snakemake workflow (config in, files and errors out) and the synthetic
dataset generator command."""
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "workflow" / "lib"))



def snakemake_executable() -> str:
    explicit = os.environ.get("MOIRA_SNAKEMAKE")
    if explicit:
        return explicit
    found = shutil.which("snakemake")
    if found:
        return found
    conda = os.environ.get("CONDA_EXE") or shutil.which("conda")
    if conda:
        cand = Path(conda).resolve().parent.parent / "envs" / "moira-snakemake" / "bin" / "snakemake"
        if cand.exists():
            return str(cand)
    pytest.skip("snakemake not found (set MOIRA_SNAKEMAKE)")


@pytest.fixture(scope="session")
def repo() -> Path:
    return REPO


@pytest.fixture(scope="session")
def run_snakemake(repo):
    """Run the workflow; returns CompletedProcess (never raises)."""
    exe = snakemake_executable()

    def _run(config, *extra: str, cwd: Path | None = None, env: dict | None = None):
        """config: one path or a list of paths (later files override earlier);
        env: variables set (value) or removed (None) for this run only."""
        configs = [config] if isinstance(config, (str, Path)) else list(config)
        cmd = [exe, "--snakefile", str(repo / "workflow" / "Snakefile"),
               "--configfile", *map(str, configs), "--cores", "2", *extra]
        run_env = {**os.environ, "PATH": f"{Path(sys.executable).parent}{os.pathsep}{os.environ['PATH']}"}
        for k, v in (env or {}).items():
            if v is None:
                run_env.pop(k, None)
            else:
                run_env[k] = v
        return subprocess.run(cmd, cwd=cwd or Path(configs[0]).parent,
                              capture_output=True, text=True, env=run_env, check=False)

    return _run


@pytest.fixture(scope="session")
def synthetic(tmp_path_factory):
    """Small seeded synthetic dataset, generated once per test session."""
    from moira.synthetic import generate

    out = tmp_path_factory.mktemp("synthetic")
    return generate(out, seed=7, chrom_length=100_000)
