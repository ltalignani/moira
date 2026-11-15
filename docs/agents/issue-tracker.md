# Issue tracker

Moira's tickets live on GitHub: https://github.com/ltalignani/moira/issues (private repository).
Use the `gh` CLI.

- One issue per ticket, titled `NN: <title>`; the issue number equals the ticket number for tickets 01 to 27.
- Body sections: **What to build**, **Acceptance criteria and notes** (checkboxes), **Blocked by** (`#NN` references).
- Blocking uses GitHub's native issue dependencies (`blocked_by`), so the frontier shows in the UI:
  `gh api repos/ltalignani/moira/issues/<n>/dependencies/blocked_by` lists them;
  add one with `gh api -X POST repos/ltalignani/moira/issues/<n>/dependencies/blocked_by -F issue_id=<id of the blocking issue>`.
- Triage label: `ready-for-agent` on open, specified tickets.
- A finished ticket is closed as completed, with its checkboxes ticked; reference it from the commit message (`Closes #NN`) when the work lands.
- The frontier is the open issues whose blockers are all closed.

The PRD stays in the repository at `.scratch/moira-pipeline/PRD.md`.
