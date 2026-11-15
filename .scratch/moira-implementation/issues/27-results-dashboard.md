# 27: Results dashboard (HTML)

**What to build:** After a run, a researcher opens one HTML page that gathers every figure and table produced by the enabled analyses, organised by analysis category, the way MultiQC does for sequencing QC but for population genomics.

**Blocked by:** 05 Figure foundations, 06 PCA (can start now; later analyses add their section by declaring their outputs)

**Status:** ready-for-agent

**Decisions (proposed, to confirm before implementing):**
- One self-contained HTML file per dataset (`results/<dataset>/dashboard.html`), viewable offline: figures embedded as PNG, CSS and the small sorting/filtering script inline, no CDN or network request. No plotly (PRD environments).
- Built by default as part of the default target, switch `dashboard: false` to turn it off; rebuilt whenever one of its inputs changes.
- Sections: run overview (dataset name, groups with sizes and colours, contrasts, global seed, Moira commit, config digest, pinned environment versions); input check report and callable-mask summary per group; then one section per category and analysis with its figures, its result tables, the parameters actually used and the divergences-register entries that concern it; skipped groups and other warnings of the run.
- Optional sources appear only when present: validation report (07), benchmark summary (24), pong page (10), AI drafts (25, always labelled AI-generated with their provenance).
- Small tables are embedded (sortable, filterable); large tables (loadings, windows, segments) show their first rows, their size and a relative link to the full file.
- Each analysis declares its dashboard entries (figures, tables, title) next to its outputs, so a new analysis appears without editing the dashboard code.
- The page is a local file: it may hold sample identifiers (PCA coordinates, FROH per sample), unlike the AI report inputs.

- [ ] Running the workflow on the synthetic dataset writes the dashboard with one section per enabled analysis and none for disabled ones
- [ ] Every figure of an enabled analysis is embedded and every result table is shown or linked
- [ ] The page makes no network request (no external URL in scripts, styles or images)
- [ ] Missing optional sources (validation, benchmark, pong, AI drafts) are left out without error
- [ ] `dashboard: false` removes the rule from the default target
