# PREREG: blind hindcast with the combined signal of the Atlantic-sector channels (written 2026-12-01 ~09:00, before any hindcast is computed)

Idea (Siegfried, 2026-12-01): combine the common content of several series into one stronger signal, describe its shape, and use it to predict the next maximum. Honest test: build the signal only from data up to a cut-off year, predict the later years, compare with what happened.

## Signal
C(t) = mean of the four ERSSTv6 annual channels MED, GOM, NATL_SUBPOLAR, NATL_SUBTROP (`regional/out/regional_monthly_ersst.csv`), each standardised with mean and sd of its **training** window only. Years 1901-2019 (same window as Q12). (No claim of independence of the channels: same SST product.) Single-channel control: MED alone, same procedure.

## Forecast models (all fitted on the training years 1901..T0, no information after T0)
M0 training mean; M1 linear trend continued; M2 linear trend + one sinusoid with period P chosen in 60-100 yr (step 1, least squares); M3 quadratic trend continued (nonlinear warming); M4 persistence: mean of the last 10 training years held constant.
Cut-offs T0 = 1960, 1975, 1990 (training 60, 75, 90 yr; test 59, 44, 29 yr).

## Scores
MSE of each model on the test years; skill = 1 - MSE/MSE(M0). D(T0) = skill(M2) - max(skill(M1), skill(M3), skill(M4)).
**Null:** surrogates of the four channels = per-channel quadratic trend fitted on 1901-2019 + VAR(1) noise fitted to the residuals (keeps cross-correlation; no 75-yr rhythm); 1000 surrogates; the same hindcast; statistic Dbar = mean of D over the three cut-offs; p = share of surrogates with Dbar >= data.
**Rule for "the combined sinusoid has predictive value beyond trends":** skill(M2) > 0 at all three cut-offs AND D(T0) > 0 at at least two cut-offs AND p(Dbar) < 0.05. Otherwise "no predictive value beyond trend/persistence". The single-channel comparison (MED) is reported to show whether combining helps (skill of M2 for C vs MED).

## Timing of the next maximum (descriptive, no decision rule)
For each cut-off: P and phase of M2 -> predicted year of the next maximum of the sinusoid after T0 (and the range over all P in the profile interval: gain >= max - 3.84, with the trend refitted); observed maximum of the 11-yr running mean of C in the test years (year of the highest value; flagged if at the edge of the data).
Limits (stated before): the sinusoid is fitted together with a linear trend, which is only an approximation of nonlinear warming; 1.6 cycles in total; the observed maximum within the short test window can be at the edge; all four channels share data; no claim on causes.
