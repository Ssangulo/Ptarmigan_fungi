# Findings: cached run 2026-12-22_1144

First full run since script 6 Part B was removed (2026-12-08) and the appendix was trimmed
(2026-12-21/22). About 31 minutes on 8 cores.

**Everything the appendix shows reproduces.** All 27 steps pass, including `figS2-build`, which was
missing from the harness until today. Every table and every shown figure is identical (tables by
value, PNGs by pixel, PDFs by rendered page), and 325 of 325 quoted numbers match.

**The verdict reads FINDINGS because of four images the appendix does not show:**
`figures/{phylum,class,Order,genus}_barplot_ordered_season.png`, the former Figures S2-S5 from
script 5. The committed copies date from 2026-07-09. All four October 2026 runs reported exactly
the same pixel differences, so this is old drift, not new. The committed copies were left as they are.

For information: `guild_scheme_crosswalk.csv` differs from the canonical `models/` copy in two text
cells (not shown in the appendix, no numbers affected).

The run was made at commit 4dc9415 (see `env.txt`). Its message was later shortened, so the same
content is now commit 68ae808.
