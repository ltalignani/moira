"""Config acceptance/rejection observed through the workflow seam (dry run)."""
import copy
import stat
from pathlib import Path

import pytest
import yaml


def write_cfg(tmp_path: Path, cfg: dict, name="cfg.yaml") -> Path:
    p = tmp_path / name
    p.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return p


@pytest.fixture
def base_cfg(synthetic):
    return yaml.safe_load(synthetic["config"].read_text())


def dry(run_snakemake, cfg_path):
    return run_snakemake(cfg_path, "--dry-run")


def test_valid_config_dry_run_succeeds_with_no_analysis(run_snakemake, synthetic):
    res = dry(run_snakemake, synthetic["config"])
    assert res.returncode == 0, res.stderr
    assert "Invalid Moira configuration" not in res.stdout + res.stderr


def test_missing_required_field_is_named(run_snakemake, tmp_path, base_cfg):
    cfg = copy.deepcopy(base_cfg)
    del cfg["input"]["reference"]
    res = dry(run_snakemake, write_cfg(tmp_path, cfg))
    assert res.returncode != 0
    assert "reference" in (res.stdout + res.stderr)


def test_wrong_type_is_named(run_snakemake, tmp_path, base_cfg):
    cfg = copy.deepcopy(base_cfg)
    cfg["seed"] = "forty-two"
    res = dry(run_snakemake, write_cfg(tmp_path, cfg))
    assert res.returncode != 0
    assert "seed" in (res.stdout + res.stderr)


def test_unknown_analysis_is_rejected(run_snakemake, tmp_path, base_cfg):
    cfg = copy.deepcopy(base_cfg)
    cfg["analyses"] = ["not_an_analysis"]
    res = dry(run_snakemake, write_cfg(tmp_path, cfg))
    assert res.returncode != 0
    assert "not_an_analysis" in (res.stdout + res.stderr)


def test_enabled_analysis_missing_species_parameter(run_snakemake, tmp_path, base_cfg):
    cfg = copy.deepcopy(base_cfg)
    cfg["analyses"] = ["gone2"]
    del cfg["species"]["recombination_rate"]
    res = dry(run_snakemake, write_cfg(tmp_path, cfg))
    assert res.returncode != 0
    assert "recombination_rate" in (res.stdout + res.stderr) and "gone2" in (res.stdout + res.stderr)


def test_api_key_in_config_is_rejected(run_snakemake, tmp_path, base_cfg):
    cfg = copy.deepcopy(base_cfg)
    cfg["ai"] = {"provider": "anthropic", "api_key": "sk-ant-secret-value"}
    res = dry(run_snakemake, write_cfg(tmp_path, cfg))
    assert res.returncode != 0
    assert "api_key" in (res.stdout + res.stderr)
    assert "sk-ant-secret-value" not in res.stdout + res.stderr


def test_missing_external_binary_reported_at_startup(run_snakemake, tmp_path, base_cfg):
    cfg = copy.deepcopy(base_cfg)
    cfg["analyses"] = ["gone2"]
    cfg["tools"] = {"gone2": str(tmp_path / "no" / "such" / "gone2")}
    res = dry(run_snakemake, write_cfg(tmp_path, cfg))
    assert res.returncode != 0
    assert "gone2" in (res.stdout + res.stderr) and "binary not found" in (res.stdout + res.stderr)


def test_non_responding_binary_reported_at_startup(run_snakemake, tmp_path, base_cfg):
    hang = tmp_path / "gone2"
    hang.write_text("#!/bin/sh\nsleep 60\n")
    hang.chmod(hang.stat().st_mode | stat.S_IXUSR)
    cfg = copy.deepcopy(base_cfg)
    cfg["analyses"] = ["gone2"]
    cfg["tools"] = {"gone2": str(hang), "check_timeout_s": 1}
    res = dry(run_snakemake, write_cfg(tmp_path, cfg))
    assert res.returncode != 0
    assert "gone2" in (res.stdout + res.stderr) and "did not respond" in (res.stdout + res.stderr)


def test_responding_binary_passes_startup_check(run_snakemake, tmp_path, base_cfg):
    ok = tmp_path / "gone2"
    ok.write_text("#!/bin/sh\necho usage\n")
    ok.chmod(ok.stat().st_mode | stat.S_IXUSR)
    cfg = copy.deepcopy(base_cfg)
    cfg["analyses"] = ["gone2"]
    cfg["tools"] = {"gone2": str(ok)}
    res = dry(run_snakemake, write_cfg(tmp_path, cfg))
    assert "binary not found" not in (res.stdout + res.stderr) and "did not respond" not in (res.stdout + res.stderr)


def test_local_config_overrides_dataset_config(run_snakemake, tmp_path, base_cfg):
    """Machine-specific values come from an untracked local config."""
    cfg = copy.deepcopy(base_cfg)
    cfg["analyses"] = ["gone2"]
    cfg["tools"] = {"gone2": "/definitely/missing"}
    ok = tmp_path / "gone2"
    ok.write_text("#!/bin/sh\necho usage\n")
    ok.chmod(ok.stat().st_mode | stat.S_IXUSR)
    main_cfg = write_cfg(tmp_path, cfg)
    local = write_cfg(tmp_path, {"tools": {"gone2": str(ok)}}, "local.yaml")
    res = run_snakemake([main_cfg, local], "--dry-run")
    assert "binary not found" not in (res.stdout + res.stderr)


def test_gone2_rejects_a_genetic_map(run_snakemake, tmp_path, base_cfg):
    cfg = copy.deepcopy(base_cfg)
    cfg["analyses"] = ["gone2"]
    cfg["species"]["recombination_rate"] = {"map": "/some/map.txt"}
    cfg["tools"] = {"gone2": "/bin/echo"}
    res = dry(run_snakemake, write_cfg(tmp_path, cfg))
    assert res.returncode != 0
    assert "constant" in (res.stdout + res.stderr)


def test_secret_looking_value_is_rejected_without_being_echoed(run_snakemake, tmp_path, base_cfg):
    cfg = copy.deepcopy(base_cfg)
    cfg["dataset"]["name"] = "sk-abcdefghijklmnop"
    res = dry(run_snakemake, write_cfg(tmp_path, cfg))
    assert res.returncode != 0
    assert "sk-abcdefghijklmnop" not in (res.stdout + res.stderr)


def test_enabled_analysis_without_rule_warns_instead_of_silently_doing_nothing(run_snakemake, tmp_path, base_cfg):
    cfg = copy.deepcopy(base_cfg)
    cfg["analyses"] = ["karyotyping", "mcp_server"]
    cfg["inversions"] = [{"name": "inv", "chrom": "chr1", "start": 1_000, "end": 5_000}]
    res = dry(run_snakemake, write_cfg(tmp_path, cfg))
    assert res.returncode == 0
    log = res.stdout + res.stderr
    assert "'karyotyping' is enabled but has no rule yet" in log
    assert "'mcp_server' is enabled" not in log  # standalone: started on its own, not by the workflow
