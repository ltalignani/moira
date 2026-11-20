# AI report (optional module `ai_report`): one draft per analysis category, written
# by the configured provider from that category's aggregated tables only (moira.ai_report
# decides what leaves the machine). Outputs under ai_report/, never read by an analysis;
# the dashboard shows them as optional sources. No key in the environment: warns, runs
# nothing. ai.dry_run: writes and prints each request, calls nothing.
import os

from moira import ai_report as moira_ai
from moira.analyses import CATEGORIES as _CATEGORIES, OPTIONAL_LAYERS, dashboard_section as _dashboard_section
from moira.dashboard import AI_DRAFT
from moira.resources import attempt_mem

AI_DIR = RESULTS / "ai_report"
AI_SCRIPT = Path(workflow.basedir) / "scripts" / "ai_report.py"
AI_CATEGORIES = []  # categories drafted in this run, in report order
AI_DASHBOARD = []  # their dashboard sources (dashboard.smk reads them)
AI_CFG = moira_ai.ai_cfg(config) if "ai_report" in config["analyses"] else {}
_metadata = config["input"]["metadata"]


def ai_entries(category):
    return [e for e in DASHBOARD if _dashboard_section(e["analysis"]) == category and e["tables"]]


def ai_files(category):
    """The request, draft and provenance paths of a category (or of the {category} wildcard)."""
    return {k: AI_DIR / v for k, v in moira_ai.output_files(category).items()}


if enable_analysis("ai_report", moira_ai):
    _key_env = moira_ai.key_env(config)
    if not AI_CFG["dry_run"] and not os.environ.get(_key_env):
        warn(f"ai_report: {_key_env} is not set; the AI report is disabled (the rest of the run is not affected)")
    else:
        _with_tables = [c for c in _CATEGORIES if c not in OPTIONAL_LAYERS and ai_entries(c)]
        AI_CATEGORIES = _with_tables[:AI_CFG["max_calls"]]
        if len(_with_tables) > len(AI_CATEGORIES):
            warn(f"ai_report: ai.max_calls ({AI_CFG['max_calls']}) reached; no draft for "
                 + ", ".join(_with_tables[len(AI_CATEGORIES):]))
        for _c in AI_CATEGORIES:
            _f = ai_files(_c)
            if AI_CFG["dry_run"]:
                TARGETS.append(_f["request"])
            else:
                TARGETS += [_f["draft"], _f["provenance"]]
                AI_DASHBOARD.append({"id": f"ai-{_c}", "title": f"AI draft: {_CATEGORIES[_c]}", "kind": AI_DRAFT,
                                     "table": str(_f["draft"]), "provenance": str(_f["provenance"])})
AI_WILDCARD = "|".join(AI_CATEGORIES) or "(?!)"  # (?!): matches nothing
AI_VALIDATION = VAL_DIR / "report.tsv"  # read when it exists as the workflow starts


def ai_spec(category):
    return json.dumps({
        "category": category, "entries": ai_entries(category), "results": str(RESULTS), "groups": list(GROUPS),
        "metadata": _metadata["table"], "grouping_column": _metadata["grouping_column"],
        "send_group_names": AI_CFG["send_group_names"], "max_table_rows": AI_CFG["max_table_rows"],
        "validation": str(AI_VALIDATION) if AI_VALIDATION.is_file() else None,
    }, sort_keys=True)


rule ai_report_draft:
    input:
        tables=lambda wc: [t for e in ai_entries(wc.category) for t in e["tables"]],
        metadata=_metadata["table"],
        validation=[AI_VALIDATION] if AI_VALIDATION.is_file() else [],
    output:
        # a dry run writes the request only
        **({"request": ai_files("{category}")["request"]} if AI_CFG.get("dry_run") else ai_files("{category}")),
    wildcard_constraints:
        category=AI_WILDCARD,
    params:
        spec=lambda wc: ai_spec(wc.category),
        cfg=cfg_json("ai"),
        script=AI_SCRIPT,
        outdir=AI_DIR,
        cache=SCRATCH / "ai_cache",
    log:
        RESULTS / "logs" / "ai_report_draft" / "{category}.log",
    conda:
        "../envs/python-popgen.yaml"
    threads: 1
    retries: 0  # one call per draft, never repeated by a retry
    resources:
        mem_mb=attempt_mem(1000),
    benchmark:
        RESULTS / "benchmarks" / "ai_report_draft" / "{category}.tsv"
    shell:
        # stdout (the request, in a dry run) goes to the terminal; errors to the log
        "python {params.script:q} --spec-json {params.spec:q} --config-json {params.cfg:q} "
        "--outdir {params.outdir:q} --cache-dir {params.cache:q} 2> {log:q}"
