# RESULTS: multichannel phase test (run 2026-12-01; rules: PREREG_multichannel.md; script 111_multichannel.R; log out/q12_log.txt)

Channels: MED, GOM, NATL_SUBPOLAR, NATL_SUBTROP (ERSSTv6 annual); extras: Sahel JJAS rain, PSL AMO, controls WPWP, NPAC, NINO34. Null: VAR(1) fitted to the four detrended SST channels (2000 surrogates, keeps cross-correlation and red noise).

| Window / detrending | R4 at 75.8 (1 = identical phases) | max R4 (period) | p(max over 60-100) | p(R4 at 75.8) |
|---|---|---|---|---|
| 1901-2019, linear (primary) | 0.99 | 0.99 (100 yr; R4 about 0.99 at all periods) | **0.39** | **0.28** |
| 1901-2019, quadratic | 0.98 | 0.99 (65 yr) | 0.38 | 0.30 |
| 1950-2019, linear (secondary, < 1 cycle) | 0.93 | 0.96 (60 yr) | 0.44 | 0.48 |

Phases at 75.8 yr, 1901-2019 (degrees; spread 67-94): MED 84, GOM 67, NATL_SUBPOLAR 94, NATL_SUBTROP 86; amplitudes 0.70-0.94 sd. Sahel rain: phase difference to the SST mean -21 deg, amplitude 0.70 sd. PSL AMO: -2 deg, 0.96 sd (redundant). Controls: NPAC -34 deg (amp 0.53 sd), WPWP +47 deg (0.28), NINO34 149 deg (0.11).

**Decision by the stated rule: p(S) = 0.39 >= 0.05 -> "no consistent phase beyond what correlated red noise produces".** The four SST channels do point the same way (R4 = 0.99), but the VAR(1) surrogates, which contain no 75-yr rhythm, do the same (null median 0.96-0.99). The phase alignment is therefore expected from the shared slow variability and is no evidence of a rhythm at 75.8 yr (R4 is 0.99 at every period 60-100, so there is no preferred period). Sahel rain follows the same phase, but the North Pacific control also does (-34 deg, 0.53 sd), so the common slow wave is not specific to the Atlantic.
Limits as in the PREREG: 1.6 cycles; shared SST product; trend not fully removed; VAR(1) is a simple noise model; secondary window cannot separate a sinusoid from a trend. No claim on causes.
