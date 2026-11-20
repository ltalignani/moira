"""Threads and memory of the workflow's rules. Each rule declares its own default
(threads, and memory with attempt_mem); `resources.rules` in the config overrides
them per rule name (the names of the benchmark summary), without editing a rule.
Memory grows with each retry: the first attempt's value times the attempt number
(the profile allows MAX_ATTEMPTS attempts)."""
from __future__ import annotations

from .config import ConfigError

# attempts per job: the local profile's restart-times is MAX_ATTEMPTS - 1, and the
# analyses that set their own `retries` may not ask for more
MAX_ATTEMPTS = 5


def attempt_mem(mb: int):
    """Memory request growing with each retry: `mb` MB times the attempt number."""
    return lambda wildcards, attempt: mb * attempt


def overrides(cfg: dict) -> dict[str, dict]:
    return (cfg.get("resources") or {}).get("rules") or {}


def apply_overrides(rules, cfg: dict) -> None:
    """Apply resources.rules to `rules` (the workflow's rules, after every rule is
    read); an unknown rule name stops the run with the valid names."""
    by_name = {r.name: r for r in rules}
    unknown = sorted(set(overrides(cfg)) - set(by_name))
    if unknown:
        raise ConfigError("resources.rules: no rule named " + ", ".join(unknown) + " in this workflow; rules: "
                          + ", ".join(sorted(by_name)))
    for name, o in overrides(cfg).items():
        if "threads" in o:
            by_name[name].resources["_cores"] = o["threads"]
        if "mem_mb" in o:
            by_name[name].resources["mem_mb"] = attempt_mem(o["mem_mb"])


def first_attempt(rule) -> dict:
    """The threads and memory (first attempt) a rule asks for; None where they
    depend on more than the attempt (the job's wildcards or input). Reads
    Snakemake's Resource (is_evaluable, evaluate, value; checked with 9.27)."""
    def value(key):
        res = rule.resources.get(key)
        if res is None:
            return None
        try:
            v = res.evaluate(wildcards=None, attempt=1).value if res.is_evaluable() else res.value
        except (TypeError, ValueError, KeyError, AttributeError):
            return None
        return v if isinstance(v, (int, float)) else None
    return {"threads": value("_cores"), "mem_mb": value("mem_mb")}
