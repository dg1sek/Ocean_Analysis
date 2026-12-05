# Pre-registration part 2: do measured station records from before 1744 reproduce the CET effect? -- written 2026-12-04 before any of it was computed

Why: in part 1 the fixed-phase test (Alf's 75.8-yr line) was p = 0.014 for CET 1659-2026 but p = 0.18 for the 24-station composite 1744-2026, and CET 1744-2026 alone gave p = 0.27 (linear trend) / 0.099 (quadratic). The CET effect therefore sits largely in 1659-1743, where CET is not purely instrumental (Manley used diaries and the Utrecht series up to 1722; source: Wikipedia summary of CET, original not read). This part asks whether independent MEASURED series covering the early years agree. Rule from the user (memory feedback_measured-data-only): measured data only. Paris (Rousseau, from 1658) is excluded: the user does not want it unless it is measured, and it has not been established that it is. HCLIM is not downloaded.

## Data (fixed)
- De Bilt (GHCN-M v4 qcu, NLM00006260): 1706-2026, no gaps in 1706-1743 (checked).
- Padova (GHCN-M v4 qcu, ITE00115588): 1725-2009, no gaps in 1725-1743 (checked).
- Uppsala (SMHI, Bergstrom and Moberg 2002, file uppsala_tm_1722_2025.dat), column 4 = daily means as observed (NOT the urban-corrected column 5; column 5 only in the sensitivity run). Monthly mean = mean of daily values if >= 20 days exist. Caveat fixed in advance: the early series is partly composed from neighbouring stations (data id column; 1725-1749: 2325 of 9131 daily values from Risinge, 90 from Betna, 119 interpolated; 1750-1774: 470 Linkoping, 2029 Stockholm). It is a spliced record, not Uppsala alone. The values before about 1860 are called less certain by SMHI.
- CET (part 1 file, out/10_CET_annual.csv) for comparison only.
- Annual value: same as part 1 (monthly anomalies against the station's own 1901-2000 monthly mean, annual mean of >= 10 months).

## Series and window
- E = composite of De Bilt, Padova and Uppsala (mean of the available anomalies, >= 2 stations per year), years 1725-1860. Window 1725-1860 chosen so that all three exist and the late-20th-century warming is not in it (it dominated part 1's strong "periods" at 109-120 yr).
- Uppsala, De Bilt and Padova are also each tested alone in the same window (descriptive, no Holm).
- CET restricted to 1725-1860 as a comparison.

## Questions and rules
- E1 Fixed phase (period 75.8 yr, t* from part 1, same code as D2 of part 1): fit with linear trend and AR(1) errors on E 1725-1860; statistic |c|; null = linear trend + AR(1) surrogates, 5000 draws, two-sided; sign reported. This window holds 1.8 cycles, so E1 is only a weak test (see limits).
- E2 Sign check (descriptive, no p-value): for CET 1659-1743 and for E 1725-1860, is the fitted fixed-phase term "warm at Alf's maximum" in both? Reported as yes/no.
Decision (E1 only): "agrees with CET" if E1 gives c > 0 (same sign as CET's +0.22 SD) AND p < 0.05; "not confirmed" otherwise.
No tests are added after seeing the results. Negative results are reported as such.

Sensitivity (reported, no rule): Uppsala column 5 (urban-corrected); composite without Uppsala; window 1725-1900; each station alone.

## Limits fixed in advance
- 136 years hold 1.8 cycles of 75.8 yr. The test cannot separate a cycle from a slow trend or from the end of the Little Ice Age. A positive result would be weak evidence; a negative result would not refute the line.
- Three stations in one region are not independent; Uppsala is spliced; Padova and De Bilt are GHCN series whose early parts may have inhomogeneities (instrument and site changes). No adjusted data used.
- The test uses Alf's phase from a fit on 1850-2026; carrying it to 1725 assumes a constant phase.
- Part 1's CET result was seen before this was written, so this is a replication attempt rather than a fresh hypothesis.
- No causal statement; land air temperature is not sea surface temperature.
