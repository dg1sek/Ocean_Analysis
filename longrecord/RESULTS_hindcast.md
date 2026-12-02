# RESULTS: blind hindcast of the combined Atlantic-sector signal (run 2026-12-01; rules: PREREG_hindcast.md; script 112_hindcast.R; log out/q13_log.txt)

Signal: mean of four standardised ERSSTv6 channels (MED, GOM, NATL_SUBPOLAR, NATL_SUBTROP), 1901-2019, standardised on the training years only. Models fitted up to T0, scored on the later years (skill = 1 - MSE/MSE of the training mean).

| T0 | M1 linear trend | M2 trend + sinus (P chosen) | M3 quadratic | M4 persistence | D = M2 minus best other | predicted next max (range over P) | observed max, 11-yr mean |
|---|---|---|---|---|---|---|---|
| 1960 | -1.47 | -0.21 (P 60) | -1.64 | **+0.26** | -0.46 | 2004 (2004-2029) | 2014 (edge of data) |
| 1975 | **+0.59** | +0.14 (P 83) | -9.68 | -0.33 | -0.45 | 2029 (2015-2047) | 2014 (edge) |
| 1990 | +0.52 | **+0.88** (P 72) | -3.35 | -0.02 | **+0.36** | 2017 (2013-2023) | 2014 (edge) |

Dbar = -0.18; null (quadratic trend + VAR(1), 1000 surrogates): median -0.77, 95 % quantile +0.06; p = 0.20.
Single channel MED for comparison: skill of M2 0.51 / -1.28 / 0.74 (T0 1960/1975/1990) versus combined -0.21 / 0.14 / 0.88: combining helped at two cut-offs, not at 1960.
**Decision by the stated rule: no predictive value beyond trend/persistence** (skill(M2) > 0 at only two of three cut-offs, D > 0 at one of three, p = 0.20).
Reading: one of three cut-offs (1990) is a clear hit (skill 0.88, predicted maximum 2017 with range 2013-2023, observed 2014 at the edge of the data); at 1960 and 1975 the sinusoid is worse than a simple alternative, and its predicted maximum varies from 2004 to 2029 depending on the cut-off. The observed maximum itself is at the end of the record (smoothing needs 5 further years), so it is not established that the maximum has been passed.
Limits as in the PREREG: three overlapping cut-offs from one record (not independent), 1.6 cycles in total, shared SST product, linear trend + sinus is only a rough model of warming; no claim on causes.
