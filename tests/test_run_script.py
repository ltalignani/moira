"""The run script (run_moira.sh) observed as a command: its arguments, what it
prints, its journal and its exit code. A stand-in snakemake (tests/bin/
fake_snakemake) plays each case; one test runs the real Snakemake on the
synthetic dataset (dry run; the full run, which builds the conda environments,
only with MOIRA_RUN_REAL=1)."""
import os
import platform
import shutil
import signal
import stat
import subprocess
import sys
import time
from pathlib import Path

import pytest
import yaml

from conftest import snakemake_executable

REPO = Path(__file__).resolve().parent.parent
SCRIPT = REPO / "run_moira.sh"
FAKE = REPO / "tests" / "bin" / "fake_snakemake"
LOCAL = REPO / "config" / "local.yaml"
BASH_DIR = Path(shutil.which("bash")).parent  # the script needs bash 4.4+ (not macOS's /bin/bash)


def fake_conda(root: Path) -> Path:
    """A conda installation holding only a `conda` command; returns its CONDA_EXE."""
    (root / "bin").mkdir(parents=True, exist_ok=True)
    conda = root / "bin" / "conda"
    conda.write_text("#!/usr/bin/env bash\necho 'conda 26.1.0'\n")
    conda.chmod(conda.stat().st_mode | stat.S_IEXEC)
    return conda


@pytest.fixture
def case(tmp_path):
    """A working folder with a dataset config, a stand-in conda and the fake snakemake."""
    work = tmp_path / "work"
    work.mkdir()
    cfg = work / "dataset.yaml"
    cfg.write_text(yaml.safe_dump({"dataset": {"name": "x"}, "paths": {"results": "r", "scratch": "s"}}))
    conda_exe = fake_conda(tmp_path / "conda")
    record = tmp_path / "calls.txt"
    env = {**os.environ, "MOIRA_SNAKEMAKE": str(FAKE), "CONDA_EXE": str(conda_exe), "FAKE_SMK_RECORD": str(record),
           "PATH": os.pathsep.join([str(conda_exe.parent), str(Path(sys.executable).parent), str(BASH_DIR),
                                    "/usr/bin", "/bin", "/usr/sbin"])}
    for k in ("FAKE_SMK_DRYRUN_FAIL", "FAKE_SMK_RUN_FAIL", "FAKE_SMK_ENV_BUILT", "FAKE_SMK_VERSION",
              "ANTHROPIC_API_KEY"):
        env.pop(k, None)

    class Case:
        def __init__(self):
            self.work, self.cfg, self.env, self.record, self.tmp = work, cfg, env, record, tmp_path

        def run(self, *args, **env_extra):
            return subprocess.run([str(SCRIPT), str(self.cfg), *args], cwd=self.work, capture_output=True,
                                  text=True, env={**self.env, **env_extra}, check=False, timeout=120)

        def calls(self) -> list[str]:
            return self.record.read_text().splitlines() if self.record.exists() else []

        def call(self, flag: str) -> str:
            return next(c for c in self.calls() if f" {flag}" in f" {c} ")

        def journal(self) -> str:
            logs = sorted((self.work / "r" / "x" / "logs").glob("run_*.log"))
            assert len(logs) == 1, logs
            return logs[0].read_text()

    return Case()


MEM_MARGIN_PERCENT = 90  # as in run_moira.sh


def total_mem_mb() -> int:
    if platform.system() == "Darwin":
        return int(subprocess.check_output(["sysctl", "-n", "hw.memsize"])) // 2**20
    meminfo = Path("/proc/meminfo").read_text()
    return int(next(line.split()[1] for line in meminfo.splitlines() if line.startswith("MemTotal:"))) // 1024


# ---- interface ------------------------------------------------------------------------------
def test_help_and_a_missing_config(case):
    res = subprocess.run([str(SCRIPT), "--help"], capture_output=True, text=True, check=False)
    assert res.returncode == 0 and "run_moira.sh <dataset.yaml>" in res.stdout and "--unlock" in res.stdout
    res = subprocess.run([str(SCRIPT), "missing.yaml"], cwd=case.work, capture_output=True, text=True,
                         env=case.env, check=False)
    assert res.returncode != 0 and "missing.yaml: no such file" in res.stdout + res.stderr


def test_wrong_arguments_are_refused_before_anything_runs(case):
    for args, message in ((["--frobnicate"], "unknown option --frobnicate"),
                          ([str(case.cfg)], "one dataset config only"),
                          (["--cores", "zero"], "--cores and --mem-mb take a positive whole number"),
                          (["--dry-run", "--create-envs"], "--dry-run and --create-envs do not go together")):
        res = case.run(*args)
        assert res.returncode != 0 and message in res.stdout + res.stderr, args
    assert case.calls() == []


def test_an_older_bash_is_refused(case):
    old = Path("/bin/bash")  # macOS ships bash 3.2 there
    if not old.exists() or subprocess.run([str(old), "-c", "(( BASH_VERSINFO[0] < 4 ))"], check=False).returncode:
        pytest.skip("no bash older than 4 at /bin/bash")
    res = subprocess.run([str(old), str(SCRIPT), str(case.cfg)], cwd=case.work, capture_output=True, text=True,
                         env=case.env, check=False)
    assert res.returncode != 0 and "needs bash 4.4 or later" in res.stderr


def test_snakemake_runs_with_no_conda_environment_active(case):
    """With conda's base (or any environment) active, conda would put each job's environment
    in its place in the PATH, behind earlier entries (pyenv, /usr/local/bin...) whose python,
    plink2 or bcftools would then shadow the job's own; with none active it goes first."""
    seen = case.tmp / "env.txt"
    base = str(case.tmp / "conda")
    res = case.run(FAKE_SMK_ENV_RECORD=str(seen), CONDA_SHLVL="2", CONDA_PREFIX=base + "/envs/x",
                   CONDA_DEFAULT_ENV="x", CONDA_PREFIX_1=base, CONDA_PROMPT_MODIFIER="(x) ")
    assert res.returncode == 0, res.stdout + res.stderr
    lines = seen.read_text().splitlines()
    assert lines and all(l.startswith("CONDA_SHLVL= CONDA_PREFIX= CONDA_DEFAULT_ENV= CONDA_PREFIX_1= ")
                         for l in lines), lines
    assert all(str(case.tmp / "conda" / "bin") in l.split("PATH=", 1)[1] for l in lines)  # conda stays callable


def test_a_run_passes_the_profile_configs_target_resources_and_extra_arguments(case):
    res = case.run("--target", "validate", "--cores", "3", "--mem-mb", "1234", "--", "--forceall")
    assert res.returncode == 0, res.stdout + res.stderr
    run = [c for c in case.calls() if "--dry-run" not in c and "--version" not in c
           and "--list-conda-envs" not in c and "--rulegraph" not in c][-1]
    assert f"--snakefile {REPO}/workflow/Snakefile" in run and f"--profile {REPO}/profiles/local" in run
    assert f"--configfile {case.cfg}" in run
    assert (f" {LOCAL}" in run) == LOCAL.is_file()  # config/local.yaml added when present
    assert "--cores 3" in run and "--resources mem_mb=1234" in run
    # the target, then the extra arguments, right after --cores (one value): after
    # --resources or --configfile (several values), Snakemake would read the target as one more
    assert run.endswith(" --resources mem_mb=1234 --cores 3 validate --forceall")


def test_cores_and_memory_are_detected_with_a_margin(case):
    assert case.run("--dry-run").returncode == 0
    dry = case.call("--dry-run")
    assert f"--cores {os.cpu_count()}" in dry
    assert f"--resources mem_mb={total_mem_mb() * MEM_MARGIN_PERCENT // 100}" in dry


# ---- snakemake and conda ----------------------------------------------------------------------
def test_snakemake_is_found_from_moira_snakemake_then_its_environment_then_the_path(case):
    conda_root = case.tmp / "conda"
    env_bin = conda_root / "envs" / "moira-snakemake" / "bin"
    env_bin.mkdir(parents=True)
    shutil.copy(FAKE, env_bin / "snakemake")
    res = case.run("--dry-run")  # MOIRA_SNAKEMAKE comes first
    assert f"snakemake ({FAKE})" in res.stdout

    env = {k: v for k, v in case.env.items() if k != "MOIRA_SNAKEMAKE"}
    res = subprocess.run([str(SCRIPT), str(case.cfg), "--dry-run"], cwd=case.work, capture_output=True, text=True,
                         env=env, check=False)
    assert res.returncode == 0, res.stdout + res.stderr
    assert f"snakemake ({env_bin / 'snakemake'})" in res.stdout

    (env_bin / "snakemake").unlink()
    path_bin = case.tmp / "pathbin"
    path_bin.mkdir()
    shutil.copy(FAKE, path_bin / "snakemake")
    env["PATH"] = f"{path_bin}{os.pathsep}{env['PATH']}"
    res = subprocess.run([str(SCRIPT), str(case.cfg), "--dry-run"], cwd=case.work, capture_output=True, text=True,
                         env=env, check=False)
    assert res.returncode == 0, res.stdout + res.stderr
    assert f"snakemake ({path_bin / 'snakemake'})" in res.stdout


def test_snakemake_older_than_9_is_refused(case):
    res = case.run("--dry-run", FAKE_SMK_VERSION="8.30.0")
    assert res.returncode != 0
    assert "Snakemake 9 or later is needed, found 8.30.0" in res.stdout + res.stderr
    assert "workflow/envs/snakemake.yaml" in res.stdout + res.stderr


def test_conda_is_required(case):
    env = {**case.env, "CONDA_EXE": str(case.tmp / "nowhere" / "conda"),
           "PATH": os.pathsep.join([str(Path(sys.executable).parent), str(BASH_DIR), "/usr/bin", "/bin"])}
    res = subprocess.run([str(SCRIPT), str(case.cfg), "--dry-run"], cwd=case.work, capture_output=True, text=True,
                         env=env, check=False)
    assert res.returncode != 0 and "conda not found" in res.stdout + res.stderr


def test_the_conda_environments_are_reported_and_built_on_request(case):
    res = case.run("--dry-run")
    assert "conda environments: 0 of 1 built (the first run builds them: long)" in res.stdout
    res = case.run("--dry-run", FAKE_SMK_ENV_BUILT="yes")
    assert "conda environments: 1 of 1 built" in res.stdout
    res = case.run("--create-envs")
    assert res.returncode == 0, res.stdout + res.stderr
    assert any("--conda-create-envs-only" in c for c in case.calls())
    assert "--conda-create-envs-only" in case.calls()[-1]  # built, then nothing else
    assert "Conda environments built." in res.stdout
    res = case.run("--dry-run", FAKE_SMK_LIST_FAIL="1")
    assert "conda environments: could not be listed (the config check below says why)" in res.stdout


# ---- lock -------------------------------------------------------------------------------------
def test_a_leftover_lock_stops_the_run_until_unlock_is_asked(case):
    locks = case.work / ".snakemake" / "locks"
    locks.mkdir(parents=True)
    (locks / "0.output.lock").write_text("r/x/dashboard.html\n")
    res = case.run()
    assert res.returncode != 0
    assert "leftover Snakemake lock" in res.stdout and "--unlock" in res.stdout
    assert not any("--unlock" in c for c in case.calls())
    res = case.run("--unlock")
    assert res.returncode == 0, res.stdout + res.stderr
    assert any("--unlock" in c for c in case.calls()) and not list(locks.iterdir())


def test_a_lock_held_by_a_running_snakemake_is_never_unlocked(case):
    locks = case.work / ".snakemake" / "locks"
    locks.mkdir(parents=True)
    (locks / "0.output.lock").write_text("r/x/dashboard.html\n")
    live = subprocess.Popen([str(FAKE), "--fake-sleep", "60"], cwd=case.work, env=case.env, start_new_session=True)
    try:
        time.sleep(0.5)
        res = case.run("--unlock")
    finally:
        os.killpg(live.pid, signal.SIGKILL)  # the fake and its sleep
        live.wait()
    assert res.returncode != 0
    assert "a Snakemake run is already working in this folder" in res.stdout
    assert not any(c.startswith("--snakefile") and "--unlock" in c for c in case.calls())
    assert (locks / "0.output.lock").exists()


def test_a_command_that_only_names_snakemake_does_not_hold_the_lock(case):
    locks = case.work / ".snakemake" / "locks"
    locks.mkdir(parents=True)
    (locks / "0.output.lock").write_text("r/x/dashboard.html\n")
    reader = subprocess.Popen(["tail", "-f", ".snakemake/locks/0.output.lock"], cwd=case.work,
                              stdout=subprocess.DEVNULL, start_new_session=True)
    try:
        time.sleep(0.5)
        res = case.run("--unlock")
    finally:
        os.killpg(reader.pid, signal.SIGKILL)
        reader.wait()
    assert res.returncode == 0, res.stdout + res.stderr
    assert "lock: leftover lock removed" in res.stdout


# ---- AI key -----------------------------------------------------------------------------------
def test_the_ai_key_is_reported_when_the_ai_report_is_enabled(case):
    case.cfg.write_text(yaml.safe_dump({"dataset": {"name": "x"}, "paths": {"results": "r", "scratch": "s"},
                                        "analyses": ["pca", "ai_report"], "ai": {"provider": "anthropic"}}))
    res = case.run("--dry-run")
    assert "ai_report: ANTHROPIC_API_KEY is not set (the AI report will be skipped)" in res.stdout
    res = case.run("--dry-run", ANTHROPIC_API_KEY="sk-ant-x")
    assert "ai_report: ANTHROPIC_API_KEY is set" in res.stdout and "sk-ant-x" not in res.stdout


# ---- dry run ----------------------------------------------------------------------------------
def test_dry_run_shows_the_jobs_and_warnings_and_stops(case):
    res = case.run("--dry-run")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "structure_pca_run        1" in res.stdout and "Moira warning: group popC has 6 samples" in res.stdout
    assert "Dry run only: nothing was run." in res.stdout
    assert not [c for c in case.calls() if "--dry-run" not in c and "--version" not in c
                and "--list-conda-envs" not in c]


def test_a_failing_dry_run_stops_before_the_run(case):
    res = case.run(FAKE_SMK_DRYRUN_FAIL="1")
    assert res.returncode != 0
    assert "The config check failed" in res.stdout and "species.mutation_rate: required field is missing" in res.stdout
    assert not [c for c in case.calls() if "--dry-run" not in c and "--version" not in c
                and "--list-conda-envs" not in c]


# ---- run, journal and report ------------------------------------------------------------------
def test_a_successful_run_is_journaled_and_reported(case):
    results = case.work / "r" / "x"
    results.mkdir(parents=True)
    (results / "dashboard.html").write_text("<html>")
    (results / "benchmark_summary.tsv").write_text("rule\n")
    res = case.run()
    assert res.returncode == 0, res.stdout + res.stderr
    out = res.stdout
    assert "Outcome _______________ success" in out and "Duration ______________" in out
    assert f"Dashboard _____________ {results / 'dashboard.html'}" in out
    assert f"Benchmark summary _____ {results / 'benchmark_summary.tsv'}" in out
    assert "Validation report" not in out
    assert "Moira warning: group popC has 6 samples" in out.split("END OF RUN", 1)[1]
    journal = case.journal()
    assert "Outcome _______________ success" in journal and "Finished jobid: 0 (Rule: all)" in journal


def test_a_failed_run_lists_each_failed_job_once_with_its_log(case):
    res = case.run(FAKE_SMK_RUN_FAIL="1")
    assert res.returncode == 1
    report = res.stdout.split("END OF RUN", 1)[1]
    assert "Outcome _______________ failure (exit code 1)" in report
    assert report.count("  structure_pca_run: ") == 1  # once, though the retry repeated its error
    assert "structure_pca_run: r/x/logs/structure_pca_run.log" in report
    assert "diversity_fst_compute: r/x/logs/diversity_fst_compute/chr1.log" in report
    assert "Outcome _______________ failure (exit code 1)" in case.journal()


def test_an_interrupted_run_is_still_reported_and_journaled(case):
    proc = subprocess.Popen([str(SCRIPT), str(case.cfg)], cwd=case.work, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, env={**case.env, "FAKE_SMK_RUN_SLEEP": "30"},
                            start_new_session=True)
    deadline = time.time() + 30
    while not any("--dry-run" not in c and "--version" not in c and "--list-conda-envs" not in c
                  for c in case.calls()):
        assert time.time() < deadline, "the run never started"
        time.sleep(0.2)
    time.sleep(0.5)
    os.killpg(proc.pid, signal.SIGINT)  # Ctrl-C reaches the whole foreground group
    out, _ = proc.communicate(timeout=30)
    assert proc.returncode == 130
    report = out.split("END OF RUN", 1)[1]
    assert "Outcome _______________ interrupted (Ctrl-C)" in report and "Failed jobs" not in report
    assert "Outcome _______________ interrupted (Ctrl-C)" in case.journal()
    assert not list(Path(os.environ.get("TMPDIR", "/tmp")).glob("moira-run.*"))


@pytest.mark.skipif(shutil.which("dot") is None, reason="graphviz (dot) not installed")
def test_the_rule_graph_is_drawn_when_graphviz_is_there(case):
    assert case.run().returncode == 0
    assert (case.work / "r" / "x" / "logs" / "rulegraph.pdf").stat().st_size > 0


# ---- the real Snakemake -------------------------------------------------------------------------
def test_the_real_workflow_on_the_synthetic_dataset(synthetic, tmp_path):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ["pca"]
    cfg["filters"] = {"pca": {"ld": None}}
    cfg["figures"] = {"dpi": 72}
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    env = {**os.environ, "MOIRA_SNAKEMAKE": snakemake_executable()}
    res = subprocess.run([str(SCRIPT), str(p), "--dry-run", "--cores", "2"], cwd=tmp_path, capture_output=True,
                         text=True, env=env, check=False, timeout=600)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "structure_pca_run" in res.stdout and "Dry run only: nothing was run." in res.stdout
    if os.environ.get("MOIRA_RUN_REAL") != "1":
        return  # the full run builds the workflow's conda environments
    res = subprocess.run([str(SCRIPT), str(p), "--cores", "2"], cwd=tmp_path, capture_output=True, text=True,
                         env=env, check=False, timeout=7200)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "Outcome _______________ success" in res.stdout
    assert (tmp_path / "r" / cfg["dataset"]["name"] / "dashboard.html").is_file()
