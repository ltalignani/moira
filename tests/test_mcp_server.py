"""The MCP server (moira.mcp_server) exercised in memory with an MCP client, on the
synthetic dataset with the real Snakemake: read tools, refusals, a short run, the
call log and a snapshot of the tool schemas (MOIRA_UPDATE_SNAPSHOTS=1 rewrites it)."""
import json
import os
import time
from pathlib import Path

import anyio
import pytest
import yaml

pytest.importorskip("mcp")
from mcp import Client

from conftest import snakemake_executable
from moira.mcp_server import Moira, build_server

SNAPSHOT = Path(__file__).parent / "snapshots" / "mcp_tools.json"
INVERSION = {"name": "inv", "chrom": "chr2", "start": 20_000, "end": 60_000}


def make_cfg(tmp_path, dataset, control=None, analyses=("pca", "karyotyping"), **extra):
    cfg = yaml.safe_load(dataset["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = list(analyses)
    cfg["inversions"] = [INVERSION]
    cfg["dashboard"] = False
    if control is not None:
        cfg["control"] = control
    cfg.update(extra)
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return cfg, path


def results(cfg) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"]


def server_for(path: Path, *more: Path):
    return build_server(Moira([path, *more], cwd=path.parent, snakemake=snakemake_executable(), profile=None))


def call(server, *calls):
    """Results of the calls (tool name, arguments), made in one client session."""
    async def go():
        async with Client(server) as client:
            return [await client.call_tool(name, args) for name, args in calls]
    return anyio.run(go)


def ok(result) -> dict:
    assert not result.is_error, result.content[0].text
    return result.structured_content


def refused(result, *words) -> str:
    assert result.is_error
    text = result.content[0].text
    assert all(w in text for w in words), text
    return text


@pytest.fixture(scope="module")
def dataset(synthetic, tmp_path_factory):
    cfg, path = make_cfg(tmp_path_factory.mktemp("mcp"), synthetic)
    return cfg, path


def test_tool_schemas_match_the_snapshot(dataset):
    _, path = dataset

    async def go():
        async with Client(server_for(path)) as client:
            return (await client.list_tools()).tools
    tools = sorted((t.model_dump(mode="json", exclude_none=True) for t in anyio.run(go)), key=lambda t: t["name"])
    assert [t["name"] for t in tools] == ["dry_run", "list_analyses", "list_logs", "read_log",
                                         "read_validation_report", "run_status", "run_target", "validate_config"]
    if os.environ.get("MOIRA_UPDATE_SNAPSHOTS"):
        SNAPSHOT.parent.mkdir(exist_ok=True)
        SNAPSHOT.write_text(json.dumps(tools, indent=2, sort_keys=True) + "\n")
    assert tools == json.loads(SNAPSHOT.read_text())


def test_validate_config_reports_problems_of_the_launch_configs(synthetic, tmp_path, dataset):
    _, path = dataset
    assert ok(call(server_for(path), ("validate_config", {}))[0]) == {"valid": True, "errors": [], "warnings": []}
    _, bad = make_cfg(tmp_path, synthetic, analyses=("gone2",))  # needs species.recombination_rate and tools.gone2
    local = tmp_path / "local.yaml"
    local.write_text(yaml.safe_dump({"species": {"mutation_rate": 1.0e-3, "generation_time": 1}}))
    out = ok(call(server_for(bad, local), ("validate_config", {}))[0])
    assert not out["valid"]
    assert any("tools.gone2" in e for e in out["errors"])


def test_dry_run_counts_jobs_per_rule(dataset):
    _, path = dataset
    out = ok(call(server_for(path), ("dry_run", {}))[0])
    assert out["target"] == "all" and out["jobs"]["structure_pca_run"] == 1
    assert out["jobs"]["stage_subset"] == 3 and out["total"] == sum(out["jobs"].values())


def test_list_analyses_gives_category_and_state(dataset):
    _, path = dataset
    rows = {r["analysis"]: r for r in ok(call(server_for(path), ("list_analyses", {}))[0])["analyses"]}
    assert rows["pca"]["category"] == "structure" and rows["pca"]["enabled"]
    assert rows["pca"]["jobs_to_run"] == 2 and rows["pca"]["state"] == "2 jobs to run"
    assert rows["karyotyping"]["state"] == "no rules yet" and rows["karyotyping"]["enabled"]
    assert rows["h12"]["state"] == "not enabled" and not rows["h12"]["enabled"]
    assert rows["mcp_server"]["state"] == "standalone"


def test_logs_and_validation_report_are_read_only_under_the_results(dataset):
    cfg, path = dataset
    logs = results(cfg) / "logs"
    (logs / "structure_pca_run").mkdir(parents=True, exist_ok=True)
    (logs / "structure_pca_run" / "chr1.log").write_text("".join(f"line {i}\n" for i in range(300)))
    (logs / "prep_input_check.log").write_text("check\n")
    (results(cfg).parent / "secret.txt").write_text("no\n")
    server = server_for(path)
    listed, pca, tail, out_of_logs, absolute, report = call(
        server, ("list_logs", {}), ("list_logs", {"analysis": "pca"}),
        ("read_log", {"path": "structure_pca_run/chr1.log", "lines": 5}),
        ("read_log", {"path": "../../secret.txt"}), ("read_log", {"path": str(results(cfg).parent / "secret.txt")}),
        ("read_validation_report", {}))
    assert {"structure_pca_run/chr1.log", "prep_input_check.log"} <= {f["path"] for f in ok(listed)["logs"]}
    assert [f["path"] for f in ok(pca)["logs"]] == ["structure_pca_run/chr1.log"]
    assert ok(tail)["text"] == "".join(f"line {i}\n" for i in range(295, 300))
    refused(out_of_logs, "refused", "logs")
    refused(absolute, "refused")
    assert ok(report) == {"exists": False, "status": None, "rows": []}


def test_run_is_refused_unless_allowed_and_within_the_core_cap(synthetic, tmp_path, dataset):
    _, path = dataset
    no_run, = call(server_for(path), ("run_target", {"target": "all"}))
    refused(no_run, "refused", "control.allow_run")
    _, allowed = make_cfg(tmp_path, synthetic, control={"allow_run": True, "max_cores": 2})
    many, outside, dotdot, flag = call(
        server_for(allowed), ("run_target", {"target": "all", "cores": 3}),
        ("run_target", {"target": "/etc/passwd"}), ("run_target", {"target": "../other/x.tsv"}),
        ("run_target", {"target": "--forceall"}))
    refused(many, "refused", "max_cores", "2")
    for r in (outside, dotdot, flag):
        refused(r, "refused", "target")


def test_allowed_run_goes_to_the_background_and_every_call_is_logged(synthetic, tmp_path):
    cfg, path = make_cfg(tmp_path, synthetic, control={"allow_run": True}, analyses=())
    server = server_for(path)
    target = "prep/input_check/report.json"

    async def go():
        async with Client(server) as client:
            started = await client.call_tool("run_target", {"target": target})
            second = await client.call_tool("run_target", {"target": target})
            run_id = started.structured_content["run_id"]
            deadline = time.monotonic() + 300
            while True:
                status = await client.call_tool("run_status", {"run_id": run_id})
                if status.structured_content["state"] != "running" or time.monotonic() > deadline:
                    break
                await anyio.sleep(1)
            unknown = await client.call_tool("run_status", {"run_id": "nope"})
            return started, second, status, unknown
    started, second, status, unknown = anyio.run(go)
    assert ok(started)["cores"] == 1 and ok(started)["target"] == target  # max_cores unset: 1
    refused(second, "refused", "already running")
    st = ok(status)
    assert st["state"] == "finished" and st["exit_code"] == 0, st
    assert (results(cfg) / target).is_file()
    refused(unknown, "unknown run")
    calls = [json.loads(line) for line in (results(cfg) / "logs" / "mcp" / "calls.jsonl").read_text().splitlines()]
    assert [c["tool"] for c in calls[:2]] == ["run_target", "run_target"]
    assert calls[0]["arguments"]["target"] == target and calls[0]["outcome"] == "ok"
    assert calls[1]["outcome"] == "refused" and "already running" in calls[1]["message"]
    assert calls[-1]["tool"] == "run_status" and calls[-1]["outcome"] == "refused"
    assert all({"time", "duration_s"} <= set(c) for c in calls)


def test_run_is_refused_when_the_config_has_problems(synthetic, tmp_path):
    _, path = make_cfg(tmp_path, synthetic, control={"allow_run": "false", "max_cores": "4"})  # strings
    r, = call(server_for(path), ("run_target", {"target": "all"}))
    refused(r, "refused", "validate_config")


def test_symlinks_and_the_results_directory_itself_are_refused(synthetic, tmp_path):
    cfg, path = make_cfg(tmp_path, synthetic)
    outside = tmp_path / "outside.txt"
    outside.write_text("a\tb\nsecret\tvalue\n")
    (results(cfg) / "logs").mkdir(parents=True)
    (results(cfg) / "logs" / "link.log").symlink_to(outside)
    (results(cfg) / "validation").mkdir(parents=True)
    (results(cfg) / "validation" / "report.tsv").symlink_to(outside)
    _, allowed = make_cfg(tmp_path / "run", synthetic, control={"allow_run": True})
    listed, linked, report = call(server_for(path), ("list_logs", {}), ("read_log", {"path": "link.log"}),
                                  ("read_validation_report", {}))
    assert "link.log" not in {f["path"] for f in ok(listed)["logs"]}
    refused(linked, "refused")
    refused(report, "refused")
    dot, = call(server_for(allowed), ("run_target", {"target": "."}))
    refused(dot, "refused", "target")
    bad_id, = call(server_for(allowed), ("run_status", {"run_id": "run-20260101-000000-1\n"}))
    refused(bad_id, "unknown run")


def test_calls_rejected_by_the_schema_are_logged_too(dataset):
    cfg, path = dataset
    log = results(cfg) / "logs" / "mcp" / "calls.jsonl"
    before = len(log.read_text().splitlines()) if log.is_file() else 0
    wrong, missing = call(server_for(path), ("read_log", {"path": "x.log", "lines": "many"}), ("run_status", {}))
    assert wrong.is_error and missing.is_error
    calls = [json.loads(x) for x in log.read_text().splitlines()[before:]]
    assert [(c["tool"], c["outcome"]) for c in calls] == [("read_log", "error"), ("run_status", "error")]
    assert calls[0]["arguments"] == {"path": "x.log", "lines": "many"}
