# 10: pong optional module

**What to build:** A researcher can optionally align ADMIXTURE runs with pong without it being part of the default environments.

**Blocked by:** 09 ADMIXTURE

**Status:** ready-for-agent

**Open point (check before implementing):** pong is mainly an interactive page served by a local web server. Check what it writes to disk. If its cluster alignment across runs and K is readable, reuse it to redraw Moira's per-K ancestry bars with colours aligned across K (Moira's own figures do not align clusters between K); otherwise keep pong for its interactive page only. Link the pong page from the dashboard (27).

- [ ] pong runs in a separate environment created only when the module is enabled
- [ ] The module is off by default and absent from required outputs
- [ ] Enabling it on the synthetic dataset produces its alignment outputs from the ADMIXTURE results
