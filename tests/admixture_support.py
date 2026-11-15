"""Helpers shared by the ADMIXTURE tests: a workflow config on the synthetic
dataset with ADMIXTURE alone, and the location of its outputs."""
import os
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from moira.tables import read_tsv

FAKE = Path(__file__).resolve().parent / "bin" / "fake_admixture"
PONG_ENV = Path(__file__).resolve().parent.parent / "workflow" / "envs" / "pong.yaml"
PONG_VENV = Path(__file__).resolve().parent / ".data" / "pong"


def pong_pins() -> list[str]:
    """The workflow's pong environment as pip requirements (conda `=` pins become `==`)."""
    deps = yaml.safe_load(PONG_ENV.read_text())["dependencies"]
    conda = [d.replace("=", "==") for d in deps if isinstance(d, str) and "=" in d and not d.startswith("python=")]
    pip = [x for d in deps if isinstance(d, dict) for x in d["pip"]]
    return conda + pip


def pong_bin_dir() -> Path:
    """Directory holding the `pong` command. pong needs numpy < 2, so the tests run it
    from a virtual environment with the workflow env's pins, built once into
    tests/.data/pong (network access the first time; untracked)."""
    exe = PONG_VENV / "bin" / "pong"
    if not exe.exists():
        subprocess.run([sys.executable, "-m", "venv", str(PONG_VENV)], check=True)
        subprocess.run([str(PONG_VENV / "bin" / "python"), "-m", "pip", "install", "-q", *pong_pins()],
                       check=True)
    return exe.parent


def run_with_pong(run_snakemake, config_path):
    """Run the workflow with `pong` first on the PATH; it must succeed."""
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("PATH", f"{pong_bin_dir()}{os.pathsep}{os.environ['PATH']}")
        res = run_snakemake(config_path)
    assert res.returncode == 0, res.stdout + res.stderr


def n_runs(params: dict) -> int:
    return params["subsets"] * params["replicates"] * (params["k_max"] - params["k_min"] + 1)


def make_cfg(tmp_path, synthetic, params, seed=11, tools=None, pong=False):
    """Write an ADMIXTURE-only config (plus the pong module with `pong`);
    `tools` defaults to the stand-in binary."""
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ["admixture", "pong"] if pong else ["admixture"]
    cfg["tools"] = tools or {"admixture": str(FAKE)}
    cfg["filters"] = {"admixture": {"ld": None}}  # the synthetic genome is too small for LD pruning
    cfg["params"] = {"admixture": params}
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    cfg["seed"] = seed
    tmp_path.mkdir(parents=True, exist_ok=True)
    config_path = tmp_path / "cfg.yaml"
    config_path.write_text(yaml.safe_dump(cfg))
    return cfg, config_path


def adm_dir(cfg) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "structure" / "admixture"


def table(path) -> list[dict]:
    return read_tsv(path)
