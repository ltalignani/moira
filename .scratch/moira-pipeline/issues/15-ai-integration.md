# Role of AI in Moira (API key and control via Claude)

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: none (08 closed)
Assignee: loic (claimed by Claude session)

## Question

The user wants the pipeline to integrate an AI with an API key, and to be controllable via Claude. What does that mean concretely? Candidates, not exclusive: (a) Claude drives Moira (launch rules, inspect status/results) through an MCP server or CLI wrapper; (b) AI steps inside the workflow via the Anthropic API (e.g. summarising results, flagging validation divergences, drafting report text); (c) both. Decide: which role(s), which rules or stages call the API, how the API key is stored/injected (env var, never in config or git), what data may leave the machine (sample metadata, coordinates, results), cost/offline behaviour (pipeline must still run without a key), and what "control" can do (read-only vs launching jobs).

## Comments

Resolution (grilling with the user, 2026-11-13):
- Control by Claude: an MCP server shipped with Moira (Python, stdio), optional module, as the only control channel (the user chose option (a); no separate CLAUDE.md/skill channel is specified). Tools: validate the config against the schema, run `--dry-run`, list analyses and their state, read the validation report and logs, run a target. Read-only by default; running a target requires `control.allow_run: true`, with a core cap, no arbitrary shell, no result deletion, and a log of every tool call.
- AI steps in the workflow: optional module `ai_report`; after each category it sends only aggregated tables (per-group statistics, applied thresholds, validation report, gene lists) and writes a draft results/<dataset>/report/<category>.md marked as AI-generated. Never sample identifiers, coordinates, genotypes or individual metadata; group names only if `ai.send_group_names: true` (default false).
- Providers and keys: provider is a config choice (`ai.provider`: anthropic or albert); keys come only from environment variables, `ANTHROPIC_API_KEY` or `ALBERT_API_KEY`, never from config or git (the config schema rejects any key found there; .gitignore already blocks .env files). Model is a config parameter (default for anthropic `claude-sonnet-5-5`; for albert the user sets the model and base URL, the service being OpenAI-compatible, so no default). Budget in config (`max_calls`, `max_output_tokens`); `--dry-run` prints the exact content that would be sent. Without a key the module is disabled with a message and the pipeline runs normally.
- Reproducibility: AI outputs are isolated: never input to another rule, excluded from validation, accompanied by a JSON provenance file (provider, model, prompt version, input hash, timestamp), regenerated only when inputs change or on request.
