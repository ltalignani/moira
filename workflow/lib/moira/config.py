"""Dataset config validation. Fail fast, name the problem, never echo secrets."""
from __future__ import annotations

import copy
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml
from jsonschema import Draft7Validator

from .analyses import ANALYSES, CONDA_TOOLS, TOOL_CHECKS

SCHEMA_PATH = Path(__file__).resolve().parents[2] / "schemas" / "config.schema.yaml"
SECRET_KEY = re.compile(r"(api[_-]?key|secret|token|password)", re.IGNORECASE)
NOT_SECRET_KEY = re.compile(r"^max_\w*tokens$")  # a count of tokens (ai.max_output_tokens)
SECRET_VALUE = re.compile(r"^sk-[A-Za-z0-9_-]{8,}")


class ConfigError(Exception):
    """Raised with a message listing every problem found."""


def _dotted(path) -> str:
    return ".".join(str(p) for p in path) or "<config>"


def _get(cfg: dict, dotted: str):
    cur = cfg
    for part in dotted.split("."):
        if not isinstance(cur, dict) or part not in cur:
            return None
        cur = cur[part]
    return cur


def _find_secrets(node, path=()) -> list[str]:
    found = []
    if isinstance(node, dict):
        for k, v in node.items():
            if SECRET_KEY.search(str(k)) and not NOT_SECRET_KEY.match(str(k)):
                found.append(_dotted((*path, k)))
            else:
                found.extend(_find_secrets(v, (*path, k)))
    elif isinstance(node, list):
        for i, v in enumerate(node):
            found.extend(_find_secrets(v, (*path, i)))
    elif isinstance(node, str) and SECRET_VALUE.match(node):
        found.append(_dotted(path))
    return found


def load_schema() -> dict:
    return yaml.safe_load(SCHEMA_PATH.read_text())


def problems(cfg: dict) -> list[str]:
    """All problems with a config, as readable messages (empty list = valid)."""
    out: list[str] = []
    for loc in _find_secrets(cfg):
        out.append(f"{loc}: secrets such as API keys must never be set in the config; "
                   "provide them through environment variables (ANTHROPIC_API_KEY, ALBERT_API_KEY)")
    if out:
        return out  # do not validate further, nothing from the secret is echoed
    validator = Draft7Validator(load_schema())
    for err in sorted(validator.iter_errors(cfg), key=lambda e: list(e.absolute_path)):
        loc = _dotted(err.absolute_path)
        if err.validator == "required":
            missing = re.findall(r"'([^']+)' is a required property", err.message)
            loc = _dotted([*err.absolute_path, missing[0]]) if missing else loc
            out.append(f"{loc}: required field is missing")
        elif err.validator == "additionalProperties":
            extra = re.findall(r"'([^']+)'", err.message)
            out.append(f"{loc}: unknown field(s) {', '.join(extra)}")
        else:
            out.append(f"{loc}: {err.message}")
    if out:
        return out
    species = cfg.get("species") or {}
    for name in cfg["analyses"]:
        spec = ANALYSES.get(name)
        if spec is None:
            out.append(f"analyses: unknown analysis '{name}' (known: {', '.join(sorted(ANALYSES))})")
            continue
        for param in spec.get("species", []):
            if param not in species:
                out.append(f"analysis '{name}' requires species.{param}, which is not set")
        if name == "gone2" and isinstance(species.get("recombination_rate"), dict):
            out.append("analysis 'gone2' needs a constant species.recombination_rate, not a genetic map")
        if name == "phasing" and (cfg["input"].get("phased_vcf") or {}).get("files"):
            out.append("analysis 'phasing' and input.phased_vcf both give haplotypes: choose one "
                       "(drop 'phasing' from analyses, or input.phased_vcf)")
        for dotted in spec.get("needs", []):
            if _get(cfg, dotted) in (None, [], {}):
                out.append(f"analysis '{name}' requires {dotted}, which is not set")
        for other in spec.get("requires_analyses", []):
            if other not in cfg["analyses"]:
                out.append(f"analysis '{name}' requires analysis '{other}' to be enabled")
        anyof = spec.get("requires_any_analyses", [])
        if anyof and not set(anyof) & set(cfg["analyses"]):
            out.append(f"analysis '{name}' requires at least one of the analyses {', '.join(anyof)}")
        for tool in spec.get("tools", []):
            if tool not in (cfg.get("tools") or {}) and tool not in CONDA_TOOLS:
                out.append(f"analysis '{name}' requires tools.{tool} (path of the {tool} binary)")
    chroms = cfg["genome"]["chromosomes"]
    for inv in cfg.get("inversions", []):
        if inv["chrom"] not in chroms:
            out.append(f"inversions.{inv['name']}: chromosome '{inv['chrom']}' is not in genome.chromosomes")
        if inv["end"] <= inv["start"]:
            out.append(f"inversions.{inv['name']}: end must be greater than start")
    return out


MUTATION_RATE_RANGE = (1e-10, 1e-7)


def mutation_rate_warning(cfg: dict) -> str | None:
    """A warning when an enabled analysis uses species.mutation_rate and the rate lies
    outside the plausible range of a rate per site per generation (a rate per year,
    or per genome, is the usual mistake)."""
    users = [a for a in cfg.get("analyses", []) if "mutation_rate" in ANALYSES.get(a, {}).get("species", [])]
    rate = (cfg.get("species") or {}).get("mutation_rate")
    low, high = MUTATION_RATE_RANGE
    if not users or rate is None or low <= rate <= high:
        return None
    return (f"species.mutation_rate is {rate:g}, outside {low:g} to {high:g}; it must be a rate per site "
            f"per generation (used by {', '.join(users)})")


def check_tools(cfg: dict) -> list[str]:
    """Check that every external binary needed by an enabled analysis exists
    and responds (started with no arguments, killed after check_timeout_s); a
    tool listed in TOOL_CHECKS is started with its arguments and its output must
    contain its text (SHAPEIT5 exits 0 even on an unknown option). A CONDA_TOOLS
    tool left out of `tools` comes from its conda environment, built later by
    Snakemake, so it is not checked here."""
    tools = cfg.get("tools") or {}
    timeout = tools.get("check_timeout_s", 10)
    needed = sorted({t for a in cfg["analyses"] for t in ANALYSES[a].get("tools", [])} & set(tools))
    errors = []
    for tool in needed:
        path = Path(tools[tool])
        if not path.is_file():
            errors.append(f"tools.{tool}: binary not found at {path}")
            continue
        try:
            args, expected = TOOL_CHECKS.get(tool, ([], None))
            with tempfile.TemporaryDirectory() as scratch:  # some binaries write a log where they start
                res = subprocess.run([str(path), *args], capture_output=True, timeout=timeout,
                                     stdin=subprocess.DEVNULL, cwd=scratch, check=False, text=True,
                                     errors="replace")  # any exit status: the binary only has to respond
            if expected and expected not in res.stdout + res.stderr:
                errors.append(f"tools.{tool}: binary at {path} does not print the {expected} banner "
                              f"with {' '.join(args)}: not the expected program")
        except subprocess.TimeoutExpired:
            errors.append(f"tools.{tool}: binary at {path} did not respond within {timeout} s")
        except OSError as exc:
            errors.append(f"tools.{tool}: binary at {path} cannot be executed ({exc.strerror})")
    return errors


def validate(cfg: dict, check_binaries: bool = True) -> dict:
    """Return cfg with defaults applied, or raise ConfigError listing all problems."""
    errs = problems(cfg)
    if not errs and check_binaries:
        errs = check_tools(cfg)
    if errs:
        raise ConfigError("Invalid Moira configuration:\n  - " + "\n  - ".join(errs))
    cfg = copy.deepcopy(cfg)
    cfg.setdefault("min_group_size", 8)
    cfg.setdefault("dashboard", True)
    cfg["input"]["vcf"].setdefault("sites", "all")
    cfg["input"]["vcf"].setdefault("phased", False)
    return cfg


def load(paths) -> dict:
    """The config files merged in order (later files override earlier ones, as
    Snakemake's --configfile does), not validated."""
    cfg: dict = {}
    for f in paths:
        _deep_update(cfg, yaml.safe_load(Path(f).read_text()) or {})
    return cfg


def main(argv=None) -> int:
    """python -m moira.config CONFIG [LOCAL_CONFIG...] : validate and exit 0/1."""
    argv = sys.argv[1:] if argv is None else argv
    cfg = load(argv)
    try:
        validate(cfg)
    except ConfigError as exc:
        print(exc, file=sys.stderr)
        return 1
    print("config OK")
    return 0


def _deep_update(base: dict, new: dict) -> None:
    for k, v in new.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_update(base[k], v)
        else:
            base[k] = v


if __name__ == "__main__":
    sys.exit(main())
