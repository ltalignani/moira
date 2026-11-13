# Role of AI in Moira (API key and control via Claude)

Status: open
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: 08
Assignee:

## Question

The user wants the pipeline to integrate an AI with an API key, and to be controllable via Claude. What does that mean concretely? Candidates, not exclusive: (a) Claude drives Moira (launch rules, inspect status/results) through an MCP server or CLI wrapper; (b) AI steps inside the workflow via the Anthropic API (e.g. summarising results, flagging validation divergences, drafting report text); (c) both. Decide: which role(s), which rules or stages call the API, how the API key is stored/injected (env var, never in config or git), what data may leave the machine (sample metadata, coordinates, results), cost/offline behaviour (pipeline must still run without a key), and what "control" can do (read-only vs launching jobs).
