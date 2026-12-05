# Results: PREREG_forcing_split.md (run 2 of 2026-12-05 after Amendment 2; script 10_forcing_split.R; log out/10_log.txt)

Run 1 (before the correction) is kept unchanged in `out_v1_2026-12-05/` with its script `10_forcing_split_v1.R`. Run 2 differs only by the corrected AIC count in the Q1 comparison (Amendment 2): every Q1 dAIC is exactly 2 higher; p-values, periods, amplitudes, Q3 and Q4 outputs are identical to run 1 (checked file by file). Run 2 adds what Amendment 1 required but run 1 omitted (dAIC with tau re-searched), the Holm correction and printed verdicts.

Reviews: review 1 (Haiku 5.5) and review 3 (Opus 5.5), both independent subagents, reproduced all values of run 1. Their scripts and logs are in `checks/` (see `checks/README.md`).

Abbreviations: y1 = Mediterranean annual SST (ERSSTv6, MED), y2 = global annual SST; F1 = CO2 forcing, F2 = all well-mixed greenhouse gases, F3 = total forcing (includes estimated aerosol, volcanic, solar); M0 straight line, M1 forcing with one-box memory tau, M2 = M1 + sinusoid, M3 Richards curve, M4 Richards + sinusoid; AIC = Akaike information criterion (smaller is better), dAIC = improvement by the sinusoid; AR(1) = noise where each year depends on the previous one; ARMA(1,1) = noise with longer memory.

## Pre-registered results (window 1850-2019 unless stated)
| question | series / forcing | result | rule | verdict |
|---|---|---|---|---|
| Q1 sinusoid survives forcing trend | y1 F1 | best period 74 yr, dAIC 34.0, p < 0.001 (0 of 1000 AR(1) surrogates; 95 % of null below 6.8) | 65-90 yr and p < 0.05 for F1 AND F2 | |
| | y1 F2 | 74 yr, dAIC 34.9, p < 0.001 (null 95 % 6.1) | | **survives** |
| | y1 F3 (check) | 78 yr, dAIC 25.8, p < 0.001 | reported only | |
| | y2 F1 / F2 | 120 yr (grid edge), dAIC 2.7 / 2.1, p 0.262 / 0.322 | | no 65-90-yr line globally |
| | y2 F3 (check) | 119 yr (grid edge), dAIC 22.2, p < 0.001 | reported only | not a 75-yr line |
| Holm over y1, y2 (F2) | | 0.002 / 0.322 | | y1 holds |
| Q2 stability (y1, F1-F3 x 1850/1880) | | amplitude 0.162-0.291 K, (max-min)/max 44 %; last maximum 1945.7-1949.6 (3.9 yr) | amplitude < 30 % and maximum < 15 yr | **not stable** (amplitude); phase stable |
| Q3a constant forcing at 2019 level (F2) | y1 | T_eq 1.35 K (95 % 0.62-2.22); now 0.89 (0.55-1.20); still to come 0.46 (0-1.11), relative to 1850-1900 | description | see limits below |
| | y2 | T_eq 1.01 (0.59-1.74); now 0.73 (0.53-0.91); to come 0.29 (0-0.87) | | |
| Q3b Richards ceiling K (y1) | | free fit K 0.64; set with dAIC < 2: 0.32-8.00 (factor 25); best grid K 0.68, not at a bound | factor <= 2 and not at bound | **K not determined** |
| Q4 forecast 20 yr ahead (M1/F2 beats M0 AND M3 in >= 2 of 3 cut-offs) | y1 | 0 of 3 (1950: M3 better; 1975: M0 better; 2000: M3 better) | | **not met** |
| | y2 | 0 of 3 (1950 and 1975 not decidable: M3 failed; 2000: M3 better) | | **not met** |

Descriptive (Amendment 1): dAIC with tau re-searched inside M2: y1 F1 35.3 (tau 0, P 75), F2 35.0 (tau 15, P 75), F3 27.3 (P 78); y2 F1 2.9 (P 120), F2 3.0 (P 81), F3 22.2 (P 119). Window 1880-2019 (sensitivity, no p-value pre-registered): y1 F1/F2/F3 dAIC 26.9 / 27.1 / 15.2 at 73 / 73 / 77 yr; y2 F2 1.1 at 64 yr (6.7 at 72 yr with tau re-searched).
AIC comparison (whole series): y1 M0 -524.5, M1 F1/F2/F3 -531.8 / -531.5 / -551.7, M3 -539.9, M4 -570.6 (period 74); y2 M0 -839.2, M1 -848.5 / -848.6 / -854.6, M3 -851.7. M1/M2 and M3/M4 are fitted by different methods; compare across these families only roughly.

## Post-hoc checks by review 3 (NOT pre-registered; checks/c1-c4, run against run 1)
1. Noise model. AR(1) describes the M1 residuals poorly: ARMA(1,1) is better by 14 AIC units; Ljung-Box test on AR(1)-whitened residuals p = 0.027 / 0.013 / 0.002 at lags 5 / 10 / 20. With the sinusoid in the model, AR(1) is again the best noise model (AIC -95.9 vs -94.0 for ARMA(1,1)), i.e. the extra memory is largely the wave itself. Q1 surrogate test for y1 with noise fitted to the M1 residuals (which still contain the wave, therefore conservative):
   - ARMA(1,1): F2 35 of 2000 surrogates reach the observed value, p = 0.018; F1 p = 0.018 (17 of 1000). Holm with y2: 0.036.
   - long memory (ARFIMA, d = 0.47): p = 0.004; AR(2): 0 of 500, p <= 0.002.
   - With ARMA(1,1) errors inside the fit itself, dAIC drops to 18.0 (AR(2): 27.5).
   So p < 0.05 survives every noise model tried, but "p < 0.001" holds only under AR(1).
2. Window 1880-2019 (without the sparse early ERSST): y1 F2 AR(1) null p <= 0.001; ARMA(1,1) null p = 0.041 (F1: 0.046; simulation error about +-0.006). The line does not depend on the pre-1880 data, but without them it is only just significant under the stricter noise.
3. Memory time tau (y1, F2). The M1 profile has one minimum (tau 32) but is flat: every tau from 4 to 60 (grid edge) lies within dAIC 2. Consequence for Q3a, over the tau values within dAIC 2 (4-60): the warming reached so far is robust (0.83-0.89 K); the value for constant forcing is not (T_eq 0.87-1.79 K; still to come 0.04-0.90 K). In a 400-draw bootstrap 19 % of draws pick tau = 0 and 30 % tau = 60: both ends of the Q3a interval are set by the search grid, not by the data.
4. Q4. Of the six Richards fits (M3), three fail at the logistic start fit (y1 1975, y2 1950 and 1975); the three that converge all sit at the lower bound K = 0.2 (y1 1950 additionally with negative growth rate b = -0.29 and nu at its bound). In y1 2000, M3 "wins" because the bound 0.2 is almost the observed mean 0.18. Against the straight line, M1/F2 wins in 5 of 6 cut-offs. The pre-registered "not met" is formally correct but rests on a degenerate benchmark.
5. Q2. The 44 % amplitude spread comes from F3 alone (estimated aerosol, volcanic, solar forcing). With F1 and F2 only, the spread is 12 % and the last maximum 1945.7-1946.8.
6. Q3b. The free Richards fit has K = 0.64, below the highest observed annual value (0.69); K does not act as a ceiling in these data.

## What this means
- With the trend taken from the measured greenhouse-gas forcing (F1, F2), the Mediterranean keeps an oscillation of 73-78 yr, last maximum about 1946-1950, amplitude 0.16-0.29 K. It stays significant with more persistent noise and without the pre-1880 data, but with p between about 0.02 and 0.05, not p < 0.001.
- The global series shows no such line with F1/F2. With the total forcing F3 a 119-yr feature appears at the edge of the search range; it is not a 75-yr line.
- With F3 the Mediterranean amplitude shrinks by about a third: part of the 1940-1975 cool phase can be aerosol cooling. With two cycles in 170 years the data cannot separate an ocean oscillation from a forcing that itself has a wave-like shape.
- How much warming is still to come at constant forcing cannot be read from the data (0 to about 0.9 K, depending on the memory time, which is not identified). The warming reached so far (about 0.8-0.9 K in the Mediterranean relative to 1850-1900, in this model) is robust.
- Alf's ceiling K is not determined by the data.
- The forcing model forecasts better than a straight line in most cases; the comparison with the Richards curve is not informative because those fits are degenerate.

## Limits (as fixed in the PREREG, plus)
- Additivity and independence of forcing response and oscillation are assumed, not tested.
- The post-hoc noise tests were chosen after seeing run 1; they are checks, not new evidence.
- One-box memory; global forcing applied to a regional ocean with a free scale.
- No causal statement about the origin of the oscillation.
