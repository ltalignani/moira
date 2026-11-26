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
`category`: an analysis category (CATEGORIES), or PREPARATION for an optional
module that produces a data stage rather than a result (phasing; no section of
its own in the analysis categories).
`dashboard_section`: for a PREPARATION module, the category whose dashboard
section shows its entry (placed before the analyses of that category).
`needs_haplotypes`: the analysis reads phased haplotypes (moira.haplotypes picks
their source: the phased VCF or the phased stage, else the raw VCF declared
phased, else skipped).
"""

# Preparation steps listed in `analyses` that produce a data stage, not a result.
PREPARATION = "preparation"

# Analysis categories (CONTEXT.md), in report order; "ai" and "control" are optional layers.
CATEGORIES: dict[str, str] = {"structure": "Structure", "diversity": "Diversity", "demography": "Demography",
                              "selection": "Selection", "ai": "AI report", "control": "Control"}
OPTIONAL_LAYERS = ("ai", "control")  # categories of layers over the results, not of analyses of the data

# Analyses that have rules in the workflow so far; enabling any other (bar a
# standalone one) only warns.
IMPLEMENTED: set[str] = {"pca", "localpca", "admixture", "pi_theta_tajima", "fst", "doubletons", "roh", "ld_decay", "pong", "gone2", "stairway_plot", "panmixia", "h12", "xpehh", "windowed_fst_dxy", "baypass",
                        "selection_annotation", "phasing", "karyotyping", "ai_report"}

ANALYSES: dict[str, dict] = {
    # structure
    "pca": {"category": "structure", "mask_scope": "global"},
    "karyotyping": {"category": "structure", "mask_scope": "global"},  # no inversion declared: warns, runs nothing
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
    # preparation
    "phasing": {"category": PREPARATION, "dashboard_section": "selection", "species": ["recombination_rate"],
                "tools": ["shapeit5"], "rule_prefix": "phasing"},
    # optional layers
    "ai_report": {"category": "ai", "needs": ["ai.provider"]},
    "mcp_server": {"category": "control", "standalone": True},
}


# Startup check of a tool, when answering at all is not enough: the arguments it is
# started with and the text its output must contain (default: no argument, any answer).
TOOL_CHECKS: dict[str, tuple[list[str], str]] = {"shapeit5": (["--help"], "[SHAPEIT5]")}

# Tools that may be left out of `tools`: the workflow then calls this command from
# its conda package, in the environment workflow/envs/<command>.yaml.
CONDA_TOOLS: dict[str, str] = {"admixture": "openadmixture"}


def dashboard_section(analysis: str) -> str | None:
    """The category whose dashboard section shows the analysis' entry."""
    spec = ANALYSES.get(analysis, {})
    return spec.get("dashboard_section", spec.get("category"))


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
