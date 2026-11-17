"""Registry of analyses and optional modules with their declared requirements.

`species`: species parameters that must be set when the analysis is enabled
(never defaulted: a silently wrong rate gives silently wrong results).
`tools`: external binaries (declared by path) the analysis needs.
`needs`: other config entries that must be present.
`mask_scope`: "group" (per-group callable mask) or "global" (one mask for all
samples); absent = analysis does not use the mask.
`small_groups`: what to do with groups under min_group_size: "skip" (message,
no result) or "warn" (run, with a warning). Absent = no minimum.
`requires_any_analyses`: at least one of these analyses must be enabled.
`rule_prefix`: prefix of the analysis' rule names when it is not
"<category>_<analysis>" (or the analysis name itself when that starts with the
category).
`standalone`: not part of the workflow (started on its own, e.g. the MCP server);
enabling it in `analyses` has no effect on a run.
`needs_haplotypes`: the analysis reads phased haplotypes (moira.haplotypes picks
their source: the phased VCF, else the raw VCF declared phased, else skipped).
"""

# Analysis categories (CONTEXT.md), in report order; "ai" and "control" are optional layers.
CATEGORIES: dict[str, str] = {"structure": "Structure", "diversity": "Diversity", "demography": "Demography",
                              "selection": "Selection", "ai": "AI report", "control": "Control"}

# Analyses that have rules in the workflow so far; enabling any other (bar a
# standalone one) only warns.
IMPLEMENTED: set[str] = {"pca", "localpca", "admixture", "pi_theta_tajima", "fst", "doubletons", "roh", "ld_decay", "pong", "gone2", "stairway_plot", "panmixia", "h12", "xpehh", "windowed_fst_dxy", "baypass",
                        "selection_annotation"}

ANALYSES: dict[str, dict] = {
    # structure
    "pca": {"category": "structure", "mask_scope": "global"},
    "karyotyping": {"category": "structure", "mask_scope": "global", "needs": ["inversions"]},
    "localpca": {"category": "structure", "mask_scope": "global"},
    "admixture": {"category": "structure", "mask_scope": "global", "tools": ["admixture"]},
    "pong": {"category": "structure", "requires_analyses": ["admixture"], "rule_prefix": "structure_admixture_pong"},
    # diversity
    "pi_theta_tajima": {"category": "diversity", "mask_scope": "group", "small_groups": "warn"},
    "fst": {"category": "diversity", "mask_scope": "global", "small_groups": "skip"},
    "doubletons": {"category": "diversity", "mask_scope": "global", "small_groups": "skip"},
    "roh": {"category": "diversity", "mask_scope": "group", "small_groups": "warn"},
    "ld_decay": {"category": "diversity", "mask_scope": "group", "small_groups": "skip"},
    # demography
    "gone2": {"category": "demography", "mask_scope": "group", "small_groups": "skip", "species": ["recombination_rate"], "tools": ["gone2"]},
    "stairway_plot": {"category": "demography", "mask_scope": "group", "small_groups": "skip",
                      "species": ["mutation_rate", "generation_time"]},
    "panmixia": {"category": "demography", "mask_scope": "global", "small_groups": "skip"},
    # selection
    "h12": {"category": "selection", "mask_scope": "group", "small_groups": "skip", "needs_haplotypes": True},
    "xpehh": {"category": "selection", "mask_scope": "global", "small_groups": "skip",
              "needs_haplotypes": True},
    "windowed_fst_dxy": {"category": "selection", "mask_scope": "global", "small_groups": "skip"},
    "baypass": {"category": "selection", "mask_scope": "global", "small_groups": "skip", "tools": ["baypass"]},
    "selection_annotation": {"category": "selection", "needs": ["input.annotation"],
                             "requires_any_analyses": ["h12", "xpehh", "baypass"]},
    # optional layers
    "ai_report": {"category": "ai", "needs": ["ai.provider"]},
    "mcp_server": {"category": "control", "standalone": True},
}


def rule_prefix(analysis: str) -> str:
    """Prefix of the names of an analysis' rules (rule == prefix or prefix + "_...")."""
    spec = ANALYSES[analysis]
    cat = spec["category"]
    return spec.get("rule_prefix") or (analysis if analysis.startswith(cat + "_") else f"{cat}_{analysis}")


def analysis_of_rule(rule: str) -> str | None:
    """The analysis a rule belongs to (longest matching prefix), None for the
    shared rules (preparation, stages, figures, dashboard, validation)."""
    best, size = None, 0
    for a in ANALYSES:
        p = rule_prefix(a)
        if (rule == p or rule.startswith(p + "_")) and len(p) > size:
            best, size = a, len(p)
    return best
