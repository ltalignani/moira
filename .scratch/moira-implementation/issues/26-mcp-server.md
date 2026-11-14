# 26: MCP server

**What to build:** A researcher can let Claude inspect and, when explicitly allowed, run Moira through an MCP server.

**Blocked by:** 07 Validation harness and divergences register

**Status:** ready-for-agent

- [ ] Tools: validate the config, dry run, list analyses and their state, read the validation report and logs, run a target
- [ ] Read-only by default; running a target requires an explicit config switch, with a core cap, no arbitrary shell and no result deletion
- [ ] Every tool call is logged
- [ ] Tested in memory with an MCP client, including a snapshot test of tool schemas
