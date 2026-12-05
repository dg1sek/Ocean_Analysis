# Pre-registration: periodic fluctuations in long measured station records (Europe) -- written 2026-12-04 before any series was analysed

Why: the user wants concrete measured data, no model products and no reconstructions (see memory note feedback_measured-data-only). The snow reconstruction (Notarnicola 2026) and the DJF reconstruction (Luterbacher 2004) fall out of this. Station records of 250-350 years cover 3.5-4.5 cycles of a 75-yr line, three to four times more than the instrumental ocean record (1854-).

Question: does the 75.8-yr line of Alf's Mediterranean SST fit (ocean_basins_clean, period 75.8 yr, fixed phase) show up in long measured air temperature records in Europe?

## Data (fixed)
- C: Central England Temperature, monthly (Met Office HadCET: Manley 1974 / Parker et al.), file `data/meantemp_monthly_totals.txt`, 1659-2025.
- G: GHCN-Monthly v4.0.1 (NOAA NCEI, release 2026-12-03), the UNADJUSTED version `ghcnm.tavg.latest.qcu` (measured values after quality control only). The homogenised version `qcf` (adjusted) is used only for the sensitivity run, because its adjustments are model-based.
- Station rule (fixed, applied to qcu, objective, no names chosen): latitude 35-72 N, longitude 15 W - 40 E; first valid year <= 1800; at least 230 valid annual values (a year is valid if at least 10 of 12 months exist). The GHCN station UK000000000 (Central England) is dropped because C replaces it.
- Annual value: each calendar month is converted to an anomaly against the station's own monthly mean 1901-2000, the annual value is the mean of the available monthly anomalies of that year (>= 10 months). Stations need >= 50 valid years inside 1901-2000 for the reference, otherwise 1851-1950 is used and the station is flagged.
- Composite R: mean over all selected stations that have a valid value in the year, years with at least 3 stations. The composite starts where this holds and ends 2025. C is analysed separately as well (not part of R, so that its years before 1706 do not enter).
- Series in the main analysis: R (primary) and C (separate, second primary only for D1 for comparison; no extra rule).

## Questions and rules
- D1 Line in the series: ML sinusoid scan (alf_tools::sin_scan, linear trend, AR(1) errors, periods 40-120 yr in 1-yr steps), best period, AIC gain, p against 1000 AR(1) surrogates (set.seed 2026). "Present" if the best period lies within 65-90 yr with p < 0.05 for the full series AND the same holds in at least one half (split at the midpoint of the series). Same rule as C1 of the shell test and D1 of the winter test.
- D2 Alf's phase, fixed period and phase: fit y = a + b*t + c*cos(2*pi*(t - t*)/75.8) with AR(1) errors, where 75.8 yr and t* (year of the maximum, 52.6 mod 75.8) come from `ocean_basins_clean/out/02_richards_harmonisch.rds`. Statistic |c|, null = linear trend + AR(1) surrogates, 5000 draws, two-sided; the sign of c (warm or cold phase of the air temperature at Alf's ocean maximum) is reported, not assumed. No period or phase is searched, so there is no look-elsewhere effect. R and C are tested.
- D3 Holm correction over D1 (R) and D2 (R). C is reported with the same rules but is not counted in Holm (it overlaps R after 1706).
Sensitivity (no rule, reported): homogenised qcf data; DJF-only and JJA-only composites; the first 250 years and the last 250 years separately; station-by-station list of how many selected stations have a best period within 65-90 yr (descriptive).
No tests are added after seeing the results. Negative results are reported as such.

## Limits fixed in advance
- Land air temperature in Europe is not sea surface temperature. Even a clean line in these stations would not show a link to the ocean; it would only show a ~75-yr component in measured European temperature at Alf's phase. No causal statement.
- Unadjusted station records contain inhomogeneities (instrument and screen changes, station moves, urban growth), especially before about 1880. This can produce steps or trends; the linear trend in the model covers only a smooth part. The homogenised sensitivity run is meant to show how much this matters.
- Stations in the same region are strongly correlated; the stations are not independent evidence, so the composite is the single primary test.
- With 320 years the series holds about 4.2 cycles. The power to detect an amplitude of 0.1-0.2 degC against AR(1) noise is limited.
- Alf's phase comes from a fit on 1850-2026 with a poorly determined shape (K at its upper bound); extrapolating it back to 1706 assumes that the oscillation stays phase-locked for 300 years. A negative D2 therefore refutes only that assumption, not the line.
- Prediction that I (Claude) consider likely, written before looking: no line in R and a D2 close to zero; a positive result would be a surprise.
