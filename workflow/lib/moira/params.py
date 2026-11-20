"""Per-analysis parameters (`params.<analysis>` in the dataset config): defaults,
chromosome selection and the checks every analysis shares."""
from __future__ import annotations

from dataclasses import dataclass

from .config import ConfigError
from .resources import MAX_ATTEMPTS


@dataclass(frozen=True)
class Analysis:
    """One analysis' parameters: its name in `params.<name>` and its defaults."""
    name: str
    defaults: dict

    def settings(self, cfg: dict) -> dict:
        return settings(cfg, self.name, self.defaults)

    def chromosomes(self, cfg: dict) -> list[str]:
        return selected_chromosomes(cfg, self.settings(cfg))

    def regions(self, cfg: dict) -> list[dict] | None:
        """Regions of the analysis' region set, or None without one."""
        rs = self.settings(cfg).get("region_set")
        return cfg["regions"][rs] if rs else None

    def problems(self, cfg: dict, **checks) -> list[str]:
        return problems(cfg, self.name, self.settings(cfg), **checks)


def settings(cfg: dict, analysis: str, defaults: dict) -> dict:
    return {**defaults, **((cfg.get("params") or {}).get(analysis) or {})}


def selected_chromosomes(cfg: dict, s: dict) -> list[str]:
    """`chromosomes` of the analysis, or every autosome."""
    chroms = cfg["genome"]["chromosomes"]
    return s.get("chromosomes") or [c for c, v in chroms.items() if v["type"] == "autosome"]


def _is_int(x) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)


def problems(cfg: dict, analysis: str, s: dict, positive: tuple = (), non_negative: tuple = (),
             fractions: dict | None = None, region_set: bool = True) -> list[str]:
    """Shared checks: chromosomes and (for analyses that read one) the region set
    exist, integers are positive (or non-negative), fractions lie in their
    interval {key: (low_open, high, high_closed)}, retries (when the analysis has
    them) leave at most MAX_ATTEMPTS attempts."""
    out = []
    for key in positive:
        if not _is_int(s[key]) or s[key] < 1:
            out.append(f"params.{analysis}.{key}: must be a positive integer (got {s[key]!r})")
    for key in non_negative:
        if not _is_int(s[key]) or s[key] < 0:
            out.append(f"params.{analysis}.{key}: must be an integer >= 0 (got {s[key]!r})")
    if "retries" in s and not (_is_int(s["retries"]) and 0 <= s["retries"] < MAX_ATTEMPTS):
        out.append(f"params.{analysis}.retries: must be an integer from 0 to {MAX_ATTEMPTS - 1} "
                   f"({MAX_ATTEMPTS} attempts at most, as every job) (got {s['retries']!r})")
    for key, (low, high, closed) in (fractions or {}).items():
        v = s[key]
        ok = isinstance(v, (int, float)) and not isinstance(v, bool) and low < v and (v <= high if closed else v < high)
        if not ok:
            out.append(f"params.{analysis}.{key}: must be in ({low}, {high}{']' if closed else ')'} (got {v!r})")
    for c in s.get("chromosomes") or []:
        if c not in cfg["genome"]["chromosomes"]:
            out.append(f"params.{analysis}.chromosomes: '{c}' is not in genome.chromosomes")
    rs = s.get("region_set") if region_set else None
    if rs and rs not in (cfg.get("regions") or {}):
        out.append(f"params.{analysis}.region_set: unknown region set '{rs}' "
                   f"(defined: {', '.join(cfg.get('regions') or {}) or 'none'})")
    return out


def raise_if(found: list[str]) -> None:
    if found:
        raise ConfigError("Invalid Moira configuration:\n  - " + "\n  - ".join(found))
