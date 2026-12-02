# RESULTS: the ~75-yr line in a longer, independent record (run 2026-11-30 ~21:15; rules: PREREG_longrecord.md incl. Amendment 1; script 110_gray_amo.R; log out/q11_log.txt)

Data: R1 = Gray et al. 2004 tree-ring reconstruction of annual North-Atlantic SST anomalies, 1567-1990 (N = 424, 5.6 cycles of 75 yr). R2 = instrumental AMO (PSL, Kaplan), 1856-2023.

| Test | Result | Rule |
|---|---|---|
| Q11a max AIC gain 60-100 yr | 84.1 at **P = 94 yr**; p = 0.003 (AR1), 0.041 (AR2), < 0.001 (ARFIMA, d = 0.20) | p < 0.05 against all three -> **a line exists** (AR(2) only just) |
| Q11b period | profile 95 % interval **93-96 yr**; block bootstrap 89-100 yr; 75.8 outside both | **not consistent with 75.8**; not "determined in 65-90" |
| Q11c halves (1567-1778 / 1779-1990) | best periods **52 yr / 79 yr** (difference 41 %); phase difference 35 deg at the common period | halves must agree within 15 % -> **fails** |
| Q11c out-of-sample | fit 1567-1778, predict 1779-1990: skill **-0.38**; reverse: **-4.19** | skill > 0 needed in both directions -> **fails** |
| Q11d overlap with instrumental AMO 1856-1990 | r = 0.57 (annual), 0.78 (10-yr smoothed) | sanity check only |

**Decision rule result: "present but not stable / not specific to 75.8".**

Reading (plain): The long reconstruction does contain a slow rhythm of roughly 90-95 years that is unlikely to be pure red noise, but (1) it is not at 75.8 yr (the best period lies at 94 yr, 75.8 is outside both intervals), (2) it is not the same in the two halves (52 vs 79 yr), and (3) a fit in one half has no skill in the other half (negative skill both ways). So the independent record does **not** confirm a stable 75-yr rhythm; it shows at most a variable multi-decadal variability of the North Atlantic. This is the opposite of what a clock-like rhythm would give.
Limits (as stated before): proxy of unknown low-frequency fidelity (tree-ring standardization), calibration period 1856-1990 overlaps the instrumental era, North Atlantic and not Mediterranean/Sahel; AR(2) p = 0.041 is borderline; the 60-100 grid is bounded (the maximum is at 94, close to the 100 limit, but the free 50-150 search gives the same 94); only one reconstruction; the 52-yr half-1 period sits near the lower search limit. No tests of CMIP6, other proxies or Sahel rain over longer periods were done (listed in PREREG as not in this round). No claim on causes.
