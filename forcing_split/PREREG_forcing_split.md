# Pre-registration: separating a forced trend from an ocean oscillation, and does the trend converge? -- written 2026-12-05 before any of it was computed

Why (Siegfried, 2026-12-05): the basic question behind Alf's Richards curve is whether a function exists that converges, and to which temperature, with the CO2 component assumed independent of and additional to an ocean oscillation, the two having to be separated. So far the "trend" was always shaped from the temperature series itself (polynomial, solar-minima spline, Richards, GAM). Then trend and oscillation compete for the same shape: the 85-yr amplitude moves by up to 30 % with the trend choice (regional_test results), and a flexible trend (e.g. GAM) can absorb the oscillation. Here the trend is derived from an external forcing record instead.

## Data (fixed)
- y1: Mediterranean annual mean SST anomaly, ERSSTv6 (`data/regional_monthly_ersst.csv`, column MED, only years with 12 months). y2: global annual mean (`data/global_series.csv`, column `ersst`). Window 1850-2019 (the forcing series ends 2019). Sensitivity: 1880-2019 (ERSST is sparse and interpolated before about 1880).
- Forcing: IPCC AR6 effective radiative forcing by component, 1750-2019 (`data/ar6_AR6_ERF_1750-2019.csv`, copy of research/D1). The CO2 and other well-mixed-greenhouse-gas columns are computed from MEASURED concentrations (ice cores, Mauna Loa) by standard formulae; the aerosol, volcanic and solar columns are ESTIMATES (partly model-based). The three choices are labelled accordingly:
  - F1 = co2 only (measured-based).
  - F2 = co2 + ch4 + n2o + other_wmghg (measured-based).
  - F3 = total (includes aerosol, volcanic, solar: estimates).

## Models (fixed; all with AR(1) errors, maximum likelihood, alf_tools functions or equivalents)
- Response to forcing: one-box exponential memory. x_t = F convolved with an exponential kernel of e-folding time tau (years), tau searched on integer years 0-60 (profile likelihood); level a and scale beta free.
- M0: a + linear trend.
- M1: a + beta * x_t (forcing only).
- M2: M1 + one sinusoid (period searched 40-120 yr in 1-yr steps, free amplitude and phase).
- M3: Alf's Richards curve (as in ocean_basins_clean/02; K bounded 0.2-8.0) without sinusoid.
- M4: M3 + one sinusoid (his model).
Model selection by AIC (parameters counted, tau included for M1/M2).

## Questions and rules
- Q1 Does a sinusoid survive once the trend comes from the forcing? DAIC(M2 vs M1) and its best period, for F1, F2, F3 and for y1, y2. Null: M1 fit + AR(1) surrogates, 1000 draws (set.seed(2026)), p = share of null best DAIC >= observed. "Survives" if the best period lies within 65-90 yr and p < 0.05 for F1 AND F2 in y1. Holm over y1 and y2 for the F2 case. F3 is reported as a check only.
- Q2 Stability of the oscillation: amplitude and phase (year of maximum, modulo the period) of the best sinusoid across F1, F2, F3 and across the two windows. "Stable" if the amplitude varies by less than 30 % and the maximum year by less than 15 yr across all six combinations for y1.
- Q3 Convergence: (a) under M1 (F2), the temperature implied for constant forcing at the 2019 level, T_eq = a + beta * F(2019) / ... i.e. beta * F_2019 relative to the 1850-1900 mean level, with a parametric AR(1) bootstrap 95 % interval (2000 draws). This assumes forcing stops rising; it says nothing about future forcing. (b) Alf's K: profile of the Richards ceiling K in M3 for y1; "K determined" only if the set of K with DAIC < 2 spans less than a factor 2 (K_high / K_low <= 2) AND the best K is not at a bound. Otherwise "not determined" (expected from earlier work: K at 8.0).
- Q4 Forecast without knowledge of the future: fit up to cut-offs 1950, 1975, 2000; forecast the next 20 yr using the OBSERVED forcing (stated: forcing is known, which favours M1/M2); compare squared error with a linear-trend extrapolation (M0) and with M3 extrapolation. "Forcing-based model beats the trends" if its mean squared error is lower than both at at least 2 of the 3 cut-offs for y1 and y2.
No tests are added after seeing the results. Negative results are reported as such. The prediction I (Claude) consider likely, written before looking: adding the aerosol-containing total (F3) reduces the mid-century wiggle and with it the sinusoid; with F1/F2 the sinusoid mostly stays but its amplitude depends on tau; K is not determined.

## Limits fixed in advance
- Aerosol, volcanic and solar forcings are estimates; with F1/F2 the mid-century aerosol effect (about 1940-1975) stays in the residual and can pass for an oscillation. With F3 the result depends on the quality of these estimates.
- The model is additive and independent by assumption (the ocean state may modify the response; "state dependence" in the pattern-effect literature). A positive result under this assumption does not test the assumption.
- One-box memory is a simplification; the global forcing is applied to a regional ocean with a free scale.
- About 170 years hold two cycles of a 75-yr line; the separation stays coarse. ERSST is sparse before about 1880 (sensitivity window).
- AR6 ERF ends in 2019; later years are not used.
- T_eq (Q3a) is the response to constant forcing; the real future depends on emissions. No causal statement about the oscillation's origin.

## Amendment 1 (2026-12-05, written before any computation; clarifies Q3 after Siegfried asked what it means, and fixes technical details)
- Q3a clarified: after fitting M1 (a, beta, tau) with F2, the warming that the model assigns to a forcing held constant at its 2019 value for ever is T_eq = beta * (F2(2019) - mean of x over 1850-1900), i.e. relative to the model level of 1850-1900. Also reported: the modelled warming at 2019, beta * (x(2019) - mean of x over 1850-1900), and their difference ("warming still to come in this model"). 95 % interval: parametric AR(1) bootstrap of the M1 fit including the tau search, 2000 draws. For y1 and y2. This is not a forecast; it presumes constant forcing. A one-box memory of at most 60 yr misses slower ocean parts, so T_eq is a lower-bound-type number.
- Q1/Q2 technical: in the surrogate null and for the observed DAIC(M2 vs M1) tau is held fixed at the M1 estimate (searching tau inside every surrogate would take hours); the observed DAIC with tau also re-searched is reported as a description. Periods 40-120 yr in 1-yr steps. The number of parameters counts the period (+1) in M2.
- AR(1) in M1/M2: iterated Prais-Winsten generalised least squares (3 iterations); AIC = n log(RSS_w/n) - log(1 - phi^2) + 2 (p + 2), p = number of regression coefficients.
- M3/M4 are fitted by non-linear least squares (minpack.lm, functions of ocean_basins_clean/R/funktionen_richards.R) to the ANNUAL series, b fixed from a logistic fit as in ocean_basins_clean/02; AR(1) enters only through the AIC (phi from the residuals; same formula, p counts A, K, nu, t0, b (+ alpha, beta, period for M4)). M4 period grid 50-110 yr in 2-yr steps. Note: Alf fits the monthly solar-spline trend, we fit the annual series.
- Q3b: profile of K on a grid of 25 values equally spaced on the log scale between 0.2 and 8.0, other parameters re-fitted with K fixed; the set of K with AIC within 2 of the best (best over the grid and the free fit).
- Q4: the "forcing-based model" is M1 with F2 (F1 and F3 reported); the forecast uses the observed forcing; the forecast does not carry the AR(1) memory (mean prediction). Test windows: 1951-1970, 1976-1995, 2001-2019 (19 yr, forcing ends 2019).

## Amendment 2 (2026-12-05, written AFTER the first run and after two independent reviews; this is a documented correction, not a pre-registered rule)
Reason: review 1 (Haiku 5.5) and review 3 (Opus 5.5) found that the Q1 comparison counted tau as a parameter in M2 (scan_sin: "+ 2 * 2" = tau + period) but not in M1 (aic1 = f1$aic - 2). Since tau is held fixed in both models for the Q1 test, the consistent count is: period only (+2) in M2, nothing for tau in either. Effect: every Q1 dAIC rises by exactly 2; the surrogate statistic shifts by the same 2, so all p-values and every pre-registered verdict stay the same. The first run is kept unchanged in out_v1_2026-12-05/ (with the original script 10_forcing_split_v1.R).
Changes in 10_forcing_split.R (nothing else changed; same seed, same draws):
- scan_sin: "+ 2 * 2" replaced by "+ 2" (period). Only this line, not the M1 line, so that observed value and surrogates shift equally.
- Added, because Amendment 1 required it but the first run omitted it: the descriptive dAIC with tau re-searched inside M2 (grid tau 0-60 x period 40-120; M1 and M2 both counted with tau).
- Added the Holm correction from 11_holm_F2.R and printed verdicts for Q1 and Q2. p = 0 is reported as p < 0.001 (bound 1/(1000+1)).
- Q2 amplitude variation is computed as (max - min) / max over the six y1 combinations. This definition was not written down before; (max - min) / mean is also printed. Phase criterion: range of the year of the last maximum.
- Q4: a Richards fit (M3) that fails is reported as "not decidable" for that cut-off; it counts as not met for the rule (strict reading, as in the first run), and this is now printed.
Not changed: the parameter count of M3/M4 (b is counted, as Amendment 1 prescribes; review 1 proposed otherwise, review 3 points out that b is estimated from the same data and that the count follows Amendment 1).
Post-hoc checks by review 3, NOT pre-registered, reported separately in RESULTS (scripts and logs in checks/): Q1 surrogate test with ARMA(1,1), AR(2) and long-memory noise; p-values for the 1880-2019 window; tau profile; Q3a sensitivity to tau; diagnosis of the degenerate M3 fits in Q4.
