"""Helpers shared by the ADMIXTURE tests: a workflow config on the synthetic
dataset with ADMIXTURE alone, and the location of its outputs."""
import subprocess
import sys
from pathlib import Path

import yaml

from moira.tables import read_tsv

FAKE = Path(__file__).resolve().parent / "bin" / "fake_admixture"
# pong needs numpy < 2: it runs from its own virtual environment, built once
# (network access the first time; untracked), as the workflow's pong conda env would
PONG_VENV = Path(__file__).resolve().parent / ".data" / "pong"
PONG_PINS = ["pong==1.5", "numpy==1.26.4", "networkx==2.8.8", "munkres==1.1.4", "tornado==6.5.2"]


def pong_bin_dir() -> Path:
    """Directory holding the `pong` command, to put first on the PATH."""
    exe = PONG_VENV / "bin" / "pong"
    if not exe.exists():
        subprocess.run([sys.executable, "-m", "venv", str(PONG_VENV)], check=True)
        subprocess.run([str(PONG_VENV / "bin" / "python"), "-m", "pip", "install", "-q", *PONG_PINS],
                       check=True)
    return exe.parent


def n_runs(params: dict) -> int:
    return params["subsets"] * params["replicates"] * (params["k_max"] - params["k_min"] + 1)


def make_cfg(tmp_path, synthetic, params, seed=11, tools=None):
    """Write an ADMIXTURE-only config; `tools` defaults to the stand-in binary."""
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ["admixture"]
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
