"""Helpers shared by the ADMIXTURE tests: a workflow config on the synthetic
dataset with ADMIXTURE alone, and the location of its outputs."""
from pathlib import Path

import yaml

from moira.tables import read_tsv

FAKE = Path(__file__).resolve().parent / "bin" / "fake_admixture"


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
