# 25: AI report module

**What to build:** A researcher can optionally get AI-written draft reports from aggregated results only.

**Blocked by:** 07 Validation harness and divergences register

**Status:** ready-for-agent

- [ ] Provider is a config choice (Anthropic or Albert); keys come only from environment variables; the module is disabled with a message when no key is set and the pipeline still runs
- [ ] Only aggregated tables are sent (never sample identifiers, coordinates, genotypes or individual metadata; group names only if allowed); a dry run prints exactly what would be sent
- [ ] Output is a draft marked AI-generated with a provenance file (provider, model, prompt version, input hash, timestamp), never an input to another rule, regenerated only when inputs change or on request
- [ ] Call and token budgets are config parameters
- [ ] Tests use a fake provider and make no real API call; an optional live test is excluded by default
