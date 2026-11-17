"""MCP server (control layer): lets an MCP client such as Claude inspect Moira for
the dataset of the config files given at launch and, only when the dataset
config sets control.allow_run, run a target.

Started over stdio by the user (workflow/scripts/moira_mcp.py --configfile ...);
the client cannot pick other config files nor change the config. Tools:
validate_config, dry_run, list_analyses, list_logs, read_log,
read_validation_report (read-only), run_target and run_status.
run_target accepts only `all`, `validate`, `dashboard` or a path relative to
results/<dataset>; it runs Snakemake in the background with the launch config
files and the local profile, on at most control.max_cores cores (default 1),
one run at a time, with no other option: no shell, no forced rerun, no
deletion of results. Logs are read only under results/<dataset>/logs.
Every tool call is appended to results/<dataset>/logs/mcp/calls.jsonl (time,
tool, arguments, outcome ok/error/refused, message, duration).
"""
from __future__ import annotations

import argparse
import functools
import json
import os
import re
import subprocess
import threading
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from mcp.server.mcpserver import MCPServer
from mcp.server.mcpserver.exceptions import ToolError
from mcp.types import ToolAnnotations

from . import config as moira_config
from .analyses import ANALYSES, IMPLEMENTED, analysis_of_rule
from .tables import read_tsv

REPO = Path(__file__).resolve().parents[3]
SNAKEFILE = REPO / "workflow" / "Snakefile"
DEFAULT_PROFILE = REPO / "profiles" / "local"
NAMED_TARGETS = ("all", "validate", "dashboard")
MAX_LOG_LINES = 2000
MAX_LISTED_LOGS = 500
STATUS_TAIL = 40
DRY_RUN_TIMEOUT_S = 1800
RUN_ID = re.compile(r"^run-\d{8}-\d{6}-\d+$")
READ_ONLY = ToolAnnotations(read_only_hint=True, destructive_hint=False, idempotent_hint=True,
                            open_world_hint=False)


class Refused(ToolError):
    """A call the server will not carry out (outside what it allows)."""


@dataclass
class Run:
    run_id: str
    target: str
    cores: int
    process: subprocess.Popen


class Moira:
    """The dataset under control: its config files (fixed at launch), working
    directory, results directory and the runs started by this server."""

    def __init__(self, configfiles, cwd: Path | None = None, snakemake: str = "snakemake",
                 profile: Path | None = DEFAULT_PROFILE):
        self.cwd = Path(cwd or os.getcwd()).resolve()
        self.configfiles = [(self.cwd / f).resolve() for f in configfiles]
        self.snakemake, self.profile = snakemake, profile
        self.cfg = moira_config.load(self.configfiles)
        try:
            self.results = self.cwd / self.cfg["paths"]["results"] / self.cfg["dataset"]["name"]
        except (KeyError, TypeError) as exc:
            raise moira_config.ConfigError("the config files must set paths.results and dataset.name") from exc
        self.logs = self.results / "logs"
        self.runs_dir = self.logs / "mcp" / "runs"
        self.runs: dict[str, Run] = {}
        self._lock = threading.Lock()
        self._count = 0

    # ---- call log ----------------------------------------------------------------
    def log_call(self, tool: str, arguments: dict, outcome: str, message: str, duration: float) -> None:
        entry = {"time": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "tool": tool, "arguments": arguments,
                 "outcome": outcome, "message": message, "duration_s": round(duration, 3)}
        path = self.logs / "mcp" / "calls.jsonl"
        with self._lock:
            path.parent.mkdir(parents=True, exist_ok=True)
            with open(path, "a") as fh:
                fh.write(json.dumps(entry) + "\n")

    def logged(self, fn):
        """`fn` with each call written to the call log."""
        @functools.wraps(fn)
        def wrapper(**kwargs):
            start, outcome, message = time.monotonic(), "ok", ""
            try:
                return fn(**kwargs)
            except Refused as exc:
                outcome, message = "refused", str(exc)
                raise
            except Exception as exc:
                outcome, message = "error", str(exc) or type(exc).__name__
                raise
            finally:
                self.log_call(fn.__name__, kwargs, outcome, message, time.monotonic() - start)
        return wrapper

    # ---- Snakemake ---------------------------------------------------------------
    def command(self, *args: str) -> list[str]:
        return [self.snakemake, "--snakefile", str(SNAKEFILE), "--configfile", *map(str, self.configfiles), *args]

    def target(self, target: str) -> str:
        """The Snakemake target of an allowed target name; Refused otherwise."""
        if target in NAMED_TARGETS:
            return target
        p = Path(target)
        if not target or target.startswith("-") or p.is_absolute() or ".." in p.parts:
            raise Refused(f"refused: target must be one of {', '.join(NAMED_TARGETS)} or a path relative to "
                          f"{self.results} (got {target!r})")
        return str(self.results / p)

    def job_counts(self, target: str) -> dict[str, int]:
        """Jobs per rule a run of `target` would execute (dry run)."""
        res = subprocess.run(self.command("-n", "--quiet", "rules", self.target(target)), cwd=self.cwd,
                             capture_output=True, text=True, timeout=DRY_RUN_TIMEOUT_S, check=False)
        if res.returncode != 0:
            tail = "\n".join((res.stdout + res.stderr).splitlines()[-30:])
            raise ToolError(f"dry run failed (exit {res.returncode}):\n{tail}")
        counts, in_table = {}, False
        for line in res.stdout.splitlines():
            if line.startswith("---"):
                in_table = True
                continue
            fields = line.split()
            if not in_table or len(fields) != 2 or not fields[1].isdigit():
                in_table = in_table and bool(fields)
                continue
            if fields[0] != "total":
                counts[fields[0]] = int(fields[1])
        return counts

    # ---- runs --------------------------------------------------------------------
    def active_run(self) -> Run | None:
        return next((r for r in self.runs.values() if r.process.poll() is None), None)

    def start_run(self, target: str, cores: int) -> Run:
        with self._lock:
            self._count += 1
            run_id = f"run-{time.strftime('%Y%m%d-%H%M%S')}-{self._count}"
        self.runs_dir.mkdir(parents=True, exist_ok=True)
        args = ["--cores", str(cores), *(["--profile", str(self.profile)] if self.profile else []),
                self.target(target)]
        log = open(self.runs_dir / f"{run_id}.log", "w")  # closed by the watcher  # noqa: SIM115
        process = subprocess.Popen(self.command(*args), cwd=self.cwd, stdout=log, stderr=subprocess.STDOUT,
                                   stdin=subprocess.DEVNULL, start_new_session=True)
        run = Run(run_id, target, cores, process)
        self.runs[run_id] = run

        def watch():
            code = process.wait()
            log.close()
            (self.runs_dir / f"{run_id}.exit").write_text(f"{code}\n")
        threading.Thread(target=watch, daemon=True).start()
        return run


def _tail(path: Path, lines: int) -> str:
    return "".join(path.read_text(errors="replace").splitlines(keepends=True)[-lines:])


def build_server(moira: Moira) -> MCPServer:
    server = MCPServer("moira", instructions=(
        f"Moira population-genomics pipeline, dataset '{moira.cfg['dataset']['name']}' "
        f"(results in {moira.results}). Read-only unless the dataset config sets control.allow_run."))

    def tool(description: str, annotations: ToolAnnotations = READ_ONLY):
        def register(fn):
            server.tool(description=description, annotations=annotations)(moira.logged(fn))
            return fn
        return register

    @tool("Validate the launch config files: schema, analysis requirements and external binaries. "
          "Returns valid, the errors and the warnings.")
    def validate_config() -> dict[str, Any]:
        errors = moira_config.problems(moira.cfg)
        if not errors:
            errors = moira_config.check_tools(moira.cfg)
        warning = None if errors else moira_config.mutation_rate_warning(moira.cfg)
        return {"valid": not errors, "errors": errors, "warnings": [warning] if warning else []}

    @tool("Dry run of a target (all, validate, dashboard, or a path relative to the results directory): "
          "the number of jobs per rule that a run would execute. Nothing is run.")
    def dry_run(target: str = "all") -> dict[str, Any]:
        jobs = moira.job_counts(target)
        return {"target": target, "jobs": jobs, "total": sum(jobs.values())}

    @tool("Every analysis Moira knows: category, whether the config enables it, whether it has rules yet, "
          "and its state (up to date, N jobs to run, not enabled, no rules yet, standalone), from a dry run.")
    def list_analyses() -> dict[str, Any]:
        jobs: dict[str, int] = {}
        other = 0
        for rule, n in moira.job_counts("all").items():
            a = analysis_of_rule(rule)
            if a is None:
                other += n
            else:
                jobs[a] = jobs.get(a, 0) + n
        rows = []
        for a, spec in ANALYSES.items():
            enabled = a in moira.cfg.get("analyses", [])
            n = jobs.get(a, 0) if enabled and a in IMPLEMENTED else None
            if spec.get("standalone"):
                state = "standalone"
            elif not enabled:
                state = "not enabled"
            elif a not in IMPLEMENTED:
                state = "no rules yet"
            else:
                state = f"{n} jobs to run" if n else "up to date"
            rows.append({"analysis": a, "category": spec["category"], "enabled": enabled,
                         "has_rules": a in IMPLEMENTED, "jobs_to_run": n, "state": state})
        return {"analyses": rows, "shared_jobs_to_run": other}

    @tool("Log files of the runs (paths relative to the logs directory, with their size), optionally only "
          f"those of one analysis; at most {MAX_LISTED_LOGS}.")
    def list_logs(analysis: str | None = None) -> dict[str, Any]:
        if analysis is not None and analysis not in ANALYSES:
            raise Refused(f"refused: unknown analysis {analysis!r}")
        found = []
        for p in sorted(moira.logs.rglob("*")) if moira.logs.is_dir() else []:
            if not p.is_file():
                continue
            rel = p.relative_to(moira.logs)
            rule = rel.parts[0] if len(rel.parts) > 1 else rel.name.removesuffix(".log")
            if analysis is None or analysis_of_rule(rule) == analysis:
                found.append({"path": rel.as_posix(), "bytes": p.stat().st_size})
        return {"logs": found[:MAX_LISTED_LOGS], "truncated": len(found) > MAX_LISTED_LOGS}

    @tool(f"The last lines (default 200, at most {MAX_LOG_LINES}) of a log file, by its path relative to "
          "the logs directory (as list_logs gives it).")
    def read_log(path: str, lines: int = 200) -> dict[str, Any]:
        if not 1 <= lines <= MAX_LOG_LINES:
            raise Refused(f"refused: lines must be between 1 and {MAX_LOG_LINES}")
        root = moira.logs.resolve()
        full = (root / path).resolve()
        if Path(path).is_absolute() or not full.is_relative_to(root):
            raise Refused(f"refused: only files under the logs directory {moira.logs} can be read")
        if not full.is_file():
            raise ToolError(f"no log file {path}")
        return {"path": path, "text": _tail(full, lines)}

    @tool("The validation report (validation/report.tsv: one row per reference compared) and its status, "
          "written by the validate target.")
    def read_validation_report() -> dict[str, Any]:
        report, status = moira.results / "validation" / "report.tsv", moira.results / "validation" / "status.txt"
        return {"exists": report.is_file(), "status": status.read_text().strip() if status.is_file() else None,
                "rows": read_tsv(report) if report.is_file() else []}

    @tool("Start a run of a target (all, validate, dashboard, or a path relative to the results directory) "
          "in the background on `cores` cores. Allowed only when the dataset config sets control.allow_run; "
          "at most control.max_cores cores (default 1); one run at a time. Returns the run id for run_status.",
          ToolAnnotations(read_only_hint=False, destructive_hint=False, idempotent_hint=False,
                          open_world_hint=False))
    def run_target(target: str = "all", cores: int = 1) -> dict[str, Any]:
        control = moira.cfg.get("control") or {}
        if not control.get("allow_run"):
            raise Refused("refused: running is off; the dataset config must set control.allow_run: true")
        cap = control.get("max_cores", 1)
        if not 1 <= cores <= cap:
            raise Refused(f"refused: cores must be between 1 and control.max_cores ({cap})")
        moira.target(target)
        active = moira.active_run()
        if active:
            raise Refused(f"refused: run {active.run_id} is already running")
        run = moira.start_run(target, cores)
        return {"run_id": run.run_id, "target": target, "cores": cores,
                "log": (moira.runs_dir / f"{run.run_id}.log").relative_to(moira.logs).as_posix()}

    @tool("State of a run started by run_target: running or finished (with its exit code), and the end of "
          "its log.")
    def run_status(run_id: str) -> dict[str, Any]:
        log, done = moira.runs_dir / f"{run_id}.log", moira.runs_dir / f"{run_id}.exit"
        if not RUN_ID.match(run_id) or not log.is_file():
            raise Refused(f"refused: unknown run {run_id!r}")
        run = moira.runs.get(run_id)
        if run is not None and run.process.poll() is not None and not done.is_file():
            run.process.wait()
            for _ in range(50):  # the watcher writes the exit file right after the process ends
                if done.is_file():
                    break
                time.sleep(0.1)
        if done.is_file():
            state, code = "finished", int(done.read_text())
        elif run is not None:
            state, code = "running", None
        else:
            state, code = "unknown (started before this server)", None
        return {"run_id": run_id, "target": run.target if run else None, "state": state, "exit_code": code,
                "log_tail": _tail(log, STATUS_TAIL)}

    return server


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Moira MCP server (stdio)")
    ap.add_argument("--configfile", nargs="+", required=True, help="dataset config files, as for Snakemake")
    ap.add_argument("--snakemake", default="snakemake", help="Snakemake executable")
    ap.add_argument("--profile", type=Path, default=DEFAULT_PROFILE, help="Snakemake profile of the runs")
    a = ap.parse_args(argv)
    build_server(Moira(a.configfile, snakemake=a.snakemake, profile=a.profile)).run("stdio")
    return 0
