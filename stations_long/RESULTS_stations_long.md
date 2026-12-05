# Results: PREREG_stations_long.md (run 2026-12-04; scripts 01_select_stations.py, 10_stations_analysis.R; post hoc 11_post_hoc.R; logs in out/)

Data: GHCN-M v4.0.1 unadjusted (qcu), 24 stations selected by the fixed rule (Europe, start <= 1800, >= 230 valid years; list in out/01_selected_stations.csv; longest De Bilt 1706, Padova 1725, St Petersburg 1744, Basel 1755, Torino 1760), composite R = mean annual anomaly of the available stations, years with >= 3 stations: 1744-2026 (275 years, 3 to 24 stations per year). C = HadCET 1659-2026 (368 years). Values with a QC flag treated as missing.

## Pre-registered results
| test | series | result | rule |
|---|---|---|---|
| D1 sinusoid scan 40-120 yr | R full 1744-2026 | best period 117 yr, dAIC 4.6, p = 0.049 | needs 65-90 yr: NOT present |
| D1 | R half 1 (1744-1885) / half 2 (1886-2026) | 70 yr, p = 0.20 / 120 yr (edge), p < 0.001 | not present |
| D2 fixed period 75.8 yr and Alf's phase | R | c = +0.15 SD (about 0.13 degC), p = 0.18 | n.s. |
| D3 Holm over D1(R) and D2(R) | | 0.098 and 0.179 | nothing supported |
| D1 | C (CET) full 1659-2026 | best period 94 yr, dAIC 8.9, p = 0.007 | outside 65-90: NOT present |
| D1 | C half 1 / half 2 | 91 yr, p = 0.13 / 80 yr, p < 0.001 | half 2 alone does not count |
| D2 | C | c = +0.22 SD (about 0.16 degC), p = 0.014 | not in the Holm family by the prereg (overlaps R) |

Sensitivity (no rule): homogenised qcf data: D1 120 yr, p = 0.13; D2 p = 0.17. DJF composite: 119 yr, p = 0.19. JJA composite: 120 yr (edge), p = 0.017. First 250 years of R: 40 yr, p = 0.30. Last 250 years of R: 109 yr, p < 0.001. Single stations: the best period lies in 65-90 yr for 6 of 24 stations (the 65-90 yr range is about 31% of the scanned range, so about 7.5 of 24 would be expected by chance; the stations are not independent).

## What the pre-registered result says
- No 65-90-yr line in the composite of 24 long measured European station records (1744-2026), and no support for Alf's fixed phase (p = 0.18). By the rules fixed beforehand this is a negative result.
- The strong values (dAIC 8-15, p < 0.001) sit in the second half and in the last 250 years and have best periods of 109-120 yr, at or near the edge of the scanned range. These are what a sinusoid does with the accelerating warming in the last century; our model removes only a linear trend. They are curvature of the trend, not a 75-yr line.
- In every variant the sign of the fixed-phase term is the same ("warm at Alf's ocean maximum"); amplitude 0.13-0.16 degC against annual standard deviations of 0.7-0.9 degC. Not significant by the rules for R.
- CET alone (1659-2026) gives D2 p = 0.014 but the prereg does not count it in Holm; if it were counted in a Holm family of three it would be 0.042 with the other two. CET is one record (a composite of several English stations by Manley).

## Post hoc (NOT in the prereg; 5 variants looked at, no correction for that; treat as exploratory)
D2 on other trend models and windows (out/11_post_hoc_log.txt):
- CET 1659-2026: linear p = 0.015, quadratic trend p = 0.004.
- CET 1744-2026 (the same years as R): linear p = 0.27, quadratic p = 0.099.
- R 1744-2026 with a quadratic trend: p = 0.023 (linear: 0.18).
- So the fixed-phase term depends on the trend model and on whether the years before 1744 are included. Not robust. The 85 years before 1744 (CET only) carry much of the CET effect.

## Limits (already in the prereg, repeated)
- Land air temperature in Europe, not sea surface temperature. No causal statement.
- Unadjusted station records have steps and urban effects, especially before about 1880; the homogenised sensitivity (qcf) agrees.
- Composite membership changes with time (3 stations in the 1740s, 24 at the end).
- Alf's phase comes from a fit on 1850-2026 with poorly determined shape; carrying it back to 1744 assumes constant phase for 280 years.

## Files
`PREREG_stations_long.md`, `01_select_stations.py`, `10_stations_analysis.R`, `11_post_hoc.R`, `R/alf_tools.R`, `out/*`; raw data in `data/` (GHCN-M v4 qcu/qcf from NOAA NCEI, HadCET from the Met Office; large, can be re-downloaded).

---
# Part 2 (PREREG_stations_long_part2.md; 30_early_stations.R; out/30_early_log.txt), run 2026-12-04
Measured series before 1744: De Bilt (1706-), Padova (1725-), Uppsala (SMHI, observed column, 1722-; spliced from neighbouring stations in the early years). Paris excluded (reconstruction not wanted by the user). Window 1725-1860, 136 years (1.8 cycles).
- E1 (pre-registered) composite of the three: c = -0.08 SD ("cold at Alf's maximum"), p = 0.57. Rule "agrees with CET" (c > 0 and p < 0.05): NOT confirmed.
- E2 sign check: CET 1659-1743 warm (+0.58 SD, 85 years, under one cycle); composite 1725-1860 cold (-0.08). Signs differ.
- Sensitivity (no rule, 2000 draws, not corrected for 7 looks): Uppsala urban-corrected -0.08 (p 0.58); without Uppsala -0.44 (p 0.004); window to 1900 -0.01 (p 0.97); Uppsala alone +0.12 (p 0.46); De Bilt alone -0.20 (p 0.16); Padova alone -0.55 (p 0.006); CET alone in the same window +0.02 (p 0.89).
- Reading: the independent measured records do not reproduce the CET effect. Padova points the opposite way (cold at Alf's maximum, nominally p = 0.006), Uppsala slightly the same way, De Bilt opposite, CET about zero in the same window. No consistent sign. The CET effect therefore rests on its first 65 years (1659-1724), where it is partly built from diaries and the Utrecht series.
- Limits: 1.8 cycles cannot separate a cycle from the end of the Little Ice Age; a negative result does not refute the line. The Padova value is a post hoc single-station look and is not read as evidence for an opposite line.

---
# Overview figure and broad spectrum (EXPLORATORY, not pre-registered; 40_overview_figure.R, out/40_overview_log.txt, out/overview_fig.png)
Sinusoid scan 3-150 yr, quadratic trend, AR(1) errors; limit = 95 % of the best values of 500 AR(1) surrogates over the whole scan (composite 7.6, CET 7.8).
- Only one peak per series exceeds the limit: composite 1744-2026 at 105 yr (dAIC 10.0); CET 1659-2026 at 96 yr (dAIC 12.3). With a linear trend the same series gave 117 and 94 yr: the period moves with the trend model.
- Best value inside 65-90 yr: composite 3.4, CET 6.4 (both below the limit).
- Peaks below the limit: CET about 72 yr (6.4) and about 24 yr (6.4); composite about 25 yr (3.4). Nothing else.
- Not scanned: periods under 3 yr and over 150 yr.
- ~94-96 yr appears in CET, Luterbacher DJF (94) and Gray AMO (94); CET and Luterbacher share European data and are not independent.
