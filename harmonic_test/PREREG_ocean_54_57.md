# PREREG: Do ocean series contain a line at 5.4-5.7 yr, and is it linked to the solar 5.4-yr component?
Written 2026-12-02 BEFORE any computation of these statistics. Trigger: Alf's mail of 1.12. 22:29 ("Interessant ist, ob sie in den Meeresdaten auftaucht"). Follows PREREG_solar_ssa.md (the 5.4-yr solar component is the 2nd harmonic of the Schwabe waveform).

## Data
- Ocean: `data/regional_monthly_ersst.csv` (12 regional series, ERSST, monthly anomalies 1850-) plus `data/global_series.csv` column `ersst` (global): 13 series.
- Sun: monthly sunspot fit `SPm$fit` as rebuilt in `99h_solar_ssa.R` (SILSO daily file, not redistributed). Aligned by year*12+month.
- Pre-processing of every ocean series: remove a 20-yr centred running mean (high-pass), so that trend and multidecadal waves do not leak into the band.

## Bands
Target band T: periods 5.4-5.7 yr. Control bands (same statistics, same surrogates): C1 4.4-4.7 yr, C2 6.4-6.8 yr. ENSO makes broad power at 3-7 yr, so the question is whether T stands out from its neighbours and from red noise.

## O1: line in the ocean series (no sun involved)
Statistic: periodogram (Hann window, full length zero-padded to 2^15) of the high-passed series; R_peak = (maximum power inside the band) / (mean power in the flanks [Pc/1.35, Pc/1.06] and [Pc*1.06, Pc*1.35], Pc = band centre).
Null: AR(p) surrogates (p by AIC, order.max 24, Yule-Walker, fitted to the high-passed series), M = 1000 per series, same pre-processing and statistic. p = share of surrogates with R_peak >= observed.
Series "has a line" if p < 0.05.

## O2: link with the sun in the same band
Both series band-passed 5.0-6.2 yr (FFT, zero phase). Statistic: max over lags -2..+2 yr of |correlation| between the band-passed ocean series and the band-passed sunspot fit. Null: the same AR(p) surrogates of the ocean series (sun held fixed), maximum over the same lags. p as above.
Stability: the correlation at the best lag, computed separately for 1850-1937 and 1938-2025, must have the same sign in both halves, else "not stable".
Series "linked" if p < 0.05 and stable.

## Overall decision
- Count k of 13 series with p < 0.05 for each of O1 and O2 and for each band (T, C1, C2). Expected by chance: 0.65 of 13 (but the 13 series are correlated, so k is not binomial; stated, not corrected).
- Multiple testing over 13 series: Holm adjustment of the 13 p-values separately for O1 and O2 in T.
- "Ocean line at 5.4-5.7 yr": at least one series with Holm-adjusted p < 0.05 in T for O1 AND T clearly more often significant than both controls (k_T > k_C1 and k_T > k_C2).
- "Ocean linked to the sun at 5.4-5.7": at least one series with Holm-adjusted p < 0.05 and stable in O2 (T), and k_T larger than both controls.
- Otherwise: "no evidence in these series". Negative results will be reported as such.

## Limits stated beforehand
- Regional ERSST series before about 1880 are sparse; sample size is 175 yr, i.e. about 32 cycles; the frequency resolution (1/175 per yr) separates 5.4 from 5.7 yr only marginally.
- Band-pass correlation at best lag over +-2 yr has a built-in selection that the surrogates share.
- No causal conclusions; ENSO (NINO34) is expected to have broad power here.
