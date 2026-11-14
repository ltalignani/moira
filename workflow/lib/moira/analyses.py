"""Registry of analyses and optional modules with their declared requirements.

`species`: species parameters that must be set when the analysis is enabled
(never defaulted: a silently wrong rate gives silently wrong results).
`tools`: external binaries (declared by path) the analysis needs.
`needs`: other config entries that must be present.
`small_groups`: what to do with groups under min_group_size: "skip" (message,
no result) or "warn" (run, with a warning). Absent = no minimum.
"""

ANALYSES: dict[str, dict] = {
    # structure
    "pca": {"category": "structure"},
    "karyotyping": {"category": "structure", "needs": ["inversions"]},
    "localpca": {"category": "structure"},
    "admixture": {"category": "structure", "tools": ["admixture"]},
    "pong": {"category": "structure", "requires_analyses": ["admixture"]},
    # diversity
    "pi_theta_tajima": {"category": "diversity", "small_groups": "warn"},
    "fst": {"category": "diversity", "small_groups": "skip"},
    "doubletons": {"category": "diversity", "small_groups": "skip"},
    "roh": {"category": "diversity", "small_groups": "warn"},
    "ld_decay": {"category": "diversity", "small_groups": "skip"},
    # demography
    "gone2": {"category": "demography", "small_groups": "skip", "species": ["recombination_rate"], "tools": ["gone2"]},
    "panmixia": {"category": "demography", "small_groups": "skip", "species": ["mutation_rate"]},
    # selection
    "h12": {"category": "selection", "small_groups": "skip"},
    "xpehh": {"category": "selection", "small_groups": "skip"},
    "windowed_fst_dxy": {"category": "selection", "small_groups": "skip"},
    "baypass": {"category": "selection", "small_groups": "skip"},
    "selection_annotation": {"category": "selection", "needs": ["input.annotation"]},
    # optional layers
    "ai_report": {"category": "ai", "needs": ["ai.provider"]},
    "mcp_server": {"category": "control"},
}
