# Inventory legacy Diversity analyses

Status: closed
Type: wayfinder:research
Parent: ../MAP.md
Blocked by: none
Assignee:

## Question

For 6_GeneticDiversity (pi, Fst, doubleton sharing, vcftools vs scikit-allel vs sgkit variants) and 8_FROH_LD_decay (ROH, FROH, LD decay): list every script/notebook version, tools, inputs, outputs, parameters, accessibility/filter handling, window sizes, and which version looks most recent. Flag sgkit-based code (discarded). Write to research/02-diversity.md.

## Comments

Resolution: findings in research/02-diversity.md. Key facts: pi/theta/Tajima D via scikit-allel on accessible windows, most complete = 20251009 (phase2 AR1, full genome), 20251203 newer but free chr3 arms only; Fst: fst_analysis_simple.py is the working one, the vcftools .sh output is all zeros (placeholder SE), sgkit notebook is a discard candidate; doubleton sharing .py (2026-01-05) cleaner than notebook; ROH = 20251216 optimized + get_roh_optimized.py v2.0; LD decay = 20251216_LD_decay_Cameroon.ipynb (20251215 uses external bwambae data); population labels/sizes differ across metadata files (Daiguene 86 vs 94, Mayos 70 vs 105) and 3R extent is 37 Mb vs 53 Mb depending on analysis.
