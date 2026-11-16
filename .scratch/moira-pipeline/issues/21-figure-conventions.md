# Figure rule conventions

Status: closed
Type: wayfinder:grilling
Parent: ../MAP.md
Blocked by: none
Assignee: loic (claimed by Claude session)

## Question

Decide the conventions shared by every figure rule: output formats (png, pdf, svg) and dpi, one figure per file naming, style and fonts, categorical palette for groups and contrasts (colour-blind safe, stable across analyses), how optional metadata columns (sex, year, ecology label) colour or shape points, axis and label language, and whether figure rules read a shared style module. Composite figures stay out of scope.

## Comments

Resolution (grilling with the user, 2026-11-13; all proposals accepted, one correction: default resolution is 900 dpi, not 300):
- Formats and resolution: png and pdf by default at 900 dpi; `figures.formats` and `figures.dpi` in config (svg available).
- Drawing: all figures drawn by Python scripts with matplotlib and seaborn and a shared style module (workflow/scripts/moira_style.py) fixing fonts, text and line sizes; R analyses (LocalPCA) write tables only, drawn in Python afterwards. Two reference widths, single column 89 mm and double column 183 mm, in config.
- Group palette: colour-blind-safe categorical palette (Okabe-Ito for the first 8 groups, extended cycle with distinct markers beyond); one group-to-colour mapping for all analyses, written by an initial rule to results/<dataset>/colors.tsv (from alphabetical group order) and overridable in config (`groups.colors`).
- Metadata in figures: colour follows the grouping column by default; `figures.color_by` (default the group column) and `figures.shape_by` (off by default) in config; displayed group labels from `groups.labels`, otherwise the raw value.
- Naming and text: files `<analysis>_<what>[_<group, contrast or chromosome>].<ext>` with a data CSV beside each figure; English axis labels and text; no title on the figure by default (`figures.titles: true` adds one); no composite figures.
