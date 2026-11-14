"""Registry of analyses and optional modules with their declared requirements.

`species`: species parameters that must be set when the analysis is enabled
(never defaulted: a silently wrong rate gives silently wrong results).
`tools`: external binaries (declared by path) the analysis needs.
`needs`: other config entries that must be present.
"""

ANALYSES: dict[str, dict] = {
    # structure
    "pca": {"category": "structure"},
    "karyotyping": {"category": "structure", "needs": ["inversions"]},
    "localpca": {"category": "structure"},
    "admixture": {"category": "structure", "tools": ["admixture"]},
    "pong": {"category": "structure", "requires_analyses": ["admixture"]},
    # diversity
    "pi_theta_tajima": {"category": "diversity"},
    "fst": {"category": "diversity"},
    "doubletons": {"category": "diversity"},
    "roh": {"category": "diversity"},
    "ld_decay": {"category": "diversity"},
    # demography
    "gone2": {"category": "demography", "species": ["recombination_rate"], "tools": ["gone2"]},
    "panmixia": {"category": "demography", "species": ["mutation_rate"]},
    # selection
    "h12": {"category": "selection"},
    "xpehh": {"category": "selection"},
    "windowed_fst_dxy": {"category": "selection"},
    "baypass": {"category": "selection"},
    "selection_annotation": {"category": "selection", "needs": ["input.annotation"]},
    # optional layers
    "ai_report": {"category": "ai", "needs": ["ai.provider"]},
    "mcp_server": {"category": "control"},
}
