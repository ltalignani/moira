"""Helpers shared by the GONE2 tests: a GONE2-only workflow config and the
location of its outputs."""
from pathlib import Path

import yaml

FAKE = Path(__file__).resolve().parent / "bin" / "fake_gone2"
GROUPS = ("popA", "popB", "popC")
# the synthetic chromosomes are 100 kb: at 1e-5 per base they span about 100 cM
SPECIES = {"recombination_rate": 1e-5, "generation_time": 2.5}


def make_cfg(tmp_path, dataset, params, binary=FAKE, species=None, regions=None):
    """Write a GONE2-only config on `dataset` (a synthetic dataset); `binary`
    defaults to the stand-in."""
    cfg = yaml.safe_load(dataset["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ["gone2"]
    cfg["tools"] = {"gone2": str(binary)}
    cfg["species"] = {**cfg["species"], **(species or {})}
    cfg["params"] = {"gone2": params}
    if regions:
        cfg["regions"] = regions
    cfg["figures"] = {"dpi": 72, "formats": ["png"]}
    cfg["dashboard"] = False
    tmp_path.mkdir(parents=True, exist_ok=True)
    config_path = tmp_path / "cfg.yaml"
    config_path.write_text(yaml.safe_dump(cfg))
    return cfg, config_path


def gone2_dir(cfg) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "demography" / "gone2"
