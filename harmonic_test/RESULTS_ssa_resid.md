# Results: SSA of the Mediterranean residuals after Richards + 75.8-yr harmonic (run 2026-11-28; rules in PREREG_ssa_resid.md, `98_ssa_residuals.R`, `out/ssa_resid_mcssa.csv`, `out/ssa_resid_fig.png`)

Data: ERSST Mediterranean monthly anomaly 1850-Oct 2026 (n = 2122). Richards (K up to 50) + 75.8-yr harmonic fitted monthly; our fit ran into the K bound (K = 50, nu = 2.6, t0 = 2106) and leaves a residual sd of 0.466 K with slow leftover; Alf's fit (K up to 8) differs, so the residuals are similar but not identical.
SSA window L = floor(N/3) = 707 months = 58.9 yr (as in his script).

## What parestimate gives when it is applied to the SSA of the residuals
| group (his definition) | our period (yr) |
|---|---|
| Trend.rsd (1:2) | no oscillation (slow trend) |
| Har.rsd2 (3:7) | **23.8** |
| Har.rsd3 (4:6) | not an oscillation |
| Har.rsd4 (8:9) | **19.9** |
Alf's script prints 287, 39.7, 26 and 28.5 yr. In `Medi_residuals_ssa.decomposed.R` the call is `parestimate(s.trd, ...)`, i.e. on the SSA object `s.trd` of the solar-locked trend (from `Medi_anomaly.R`), not on `s.res75`, the SSA of the residuals that the plot shows. The printed periods therefore probably belong to another decomposition. The plot itself agrees with ours: the "base" curve repeats about every 100 yr (maxima near 1862 and 1960) and the oscillating groups have a spacing of about 22-26 yr, not 40 yr. A period of 287 yr is longer than the record (176 yr) and longer than the window (59 yr), so SSA/ESPRIT cannot determine it.

## Eigenvector periods (Fourier peak) and Monte-Carlo SSA against AR(1) noise (300 surrogates)
Components 1-4 (period "1" = slow leftover trend) are far above the noise level; this only says that the residual is not white.
Oscillatory components: **pair 5/6 at 24.5 yr** (eigenvalue 1.79/1.76 against a 95 % level of 1.18/1.13, clearly above), pair 7 at 36.8 yr and component 8 at 18.4 yr (both just above their level, 1.006 against 1.000 and 0.898 against 0.891: marginal). Components 11-12 (6.4 yr) are not distinguishable from noise.
Caveats: 12 components are tested at once (about 0.6 false hits expected at 5 %); the AR(1) null is fitted to residuals that still contain slow leftover; monthly values are strongly autocorrelated.

## Reading
1. A component of **about 24 yr** exists in the residuals and stands out from AR(1) noise. It agrees with the 20-22 yr pair found earlier in the SSA of the annual series and with the 22-yr peak of the annual residual periodogram, which was only marginal there (p = 0.067). So our earlier sentence "no significant periods" was too broad for this particular component: it applied to the 65-80 yr line in the proxies and tide gauges, not to a 22-25 yr line in the Mediterranean residuals. Evidence for it is moderate, not strong.
2. The 287 yr and 40 yr in Alf's printout are not supported by this analysis and probably result from `parestimate` being applied to the wrong SSA object.
3. Periods of about 100 yr or more cannot be told from a leftover trend in a 176-yr record with this window.
