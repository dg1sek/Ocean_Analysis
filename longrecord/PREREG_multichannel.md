# PREREG: multichannel phase test of the ~75-yr line (written 2026-12-01 ~08:00, before any phasor of these channels is computed)

Idea (Siegfried, 2026-12-01): if several series carry the same underlying rhythm, their complex amplitudes (I/Q demodulation at the same period) must point in a consistent direction; combining them should reveal the signal better than each alone. Test it, with a null that keeps the real cross-correlation of the noise.

## Channels (annual means, calendar years; all from files we already have)
- **Atlantic-sector SST channels (the test set, K = 4):** MED, GOM, NATL_SUBPOLAR, NATL_SUBTROP from ERSSTv6 (`regional/out/regional_monthly_ersst.csv`). Limitation (stated before): all four come from the same SST product and the same ship data, so they are not independent in the measurement sense.
- **Sahel JJAS rain** (GPCC, our series in `sahara/out/q9_results.rds`, 1901-2019): reported separately, not in the resultant of the SST set (a rain-SST relation may have either sign or a lag).
- **Control channels far from the Atlantic:** WPWP, NPAC, NINO34 (same file): descriptive.
- **Instrumental AMO (PSL, `longrecord/data/amon.us.long.data`)**: derived from Atlantic SST, therefore redundant with the four SST channels; reported only.
- Windows: **primary 1901-2019** (119 yr = 1.6 cycles of 75.8; the window where all channels exist and the one used before for Sahel rain); **secondary 1950-2019** (70 yr, less than one cycle; stated before to be unable to separate a sinusoid from a trend; reported without a decision).

## Method
Each channel y_k(t): remove the linear trend (primary; variant with quadratic trend as sensitivity), then regress on cos(2 pi t/P), sin(2 pi t/P) plus the trend terms: complex phasor z_k(P) = a_k - i b_k, amplitude A_k, phase phi_k. Periods P = 60..100 yr, step 1 (75.8 evaluated separately).
- **S1 phase concentration** R4(P) = |mean over the 4 SST channels of exp(i phi_k(P))| (0 = random phases, 1 = identical phases). **S2 coherent gain** G(P) = |sum_k z_k/sd_k| / sum_k |z_k/sd_k| (1 = fully aligned).
- **Null (2000 surrogates):** vector AR(1) (VAR(1)) fitted to the four detrended channels (coefficient matrix by least squares, residual covariance), simulated with 200 burn-in; this keeps the cross-correlation and the red noise of the real data, but has no 75-yr rhythm. The same detrending and phasor steps are applied. Statistic S = max over P in 60-100 of R4(P) (look-elsewhere included); p = share of surrogates with S >= the data's S. A second p-value for R4 at P = 75.8 alone.
- Sahel rain and control channels: phase difference to the circular mean of the four SST phases at the period of maximum R4 and at 75.8; descriptive.

## Decision rules (stated before)
- "A common phase-locked slow mode exists in the Atlantic sector" if p(S) < 0.05 against the VAR(1) null.
- "Consistent with a 75.8-yr rhythm" additionally requires the period of maximum R4 within 65-90 yr AND R4(75.8) p < 0.05.
- If the maximum lies elsewhere (as with the Gray series at about 94 yr): "common slow mode, not at 75.8".
- If p(S) >= 0.05: "no consistent phase beyond what correlated red noise produces".
- Whatever the outcome, no claim on the cause (internal variability vs sun). Phase consistency alone cannot separate an internal Atlantic mode (AMV) from an external rhythm.
Limits (stated before): 1.6 cycles; the four SST channels share data and global-warming trend; linear detrending leaves nonlinear warming in the series (quadratic variant reported); VAR(1) is a simple noise model; no test is made for solar phase locking.
