# 05: Figure foundations

**What to build:** All figure rules share one style module and one group-to-colour mapping, with consistent naming and output options.

**Blocked by:** 02 Groups, contrasts and input check

**Status:** done

- [x] A colour mapping file is written once per dataset from alphabetical group order and can be overridden in config
- [x] The palette is colour-blind safe (first 8 groups) with distinct markers beyond
- [x] Figures are saved as png and pdf at 900 dpi by default, formats and dpi configurable, at the 89 mm or 183 mm widths
- [x] File names follow analysis_what[_group-or-contrast] and a data table is written beside each figure
- [x] Titles are off by default and the grouping column, optional marker-shape column and display labels are configurable
