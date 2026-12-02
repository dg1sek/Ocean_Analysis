# RESULTS: ocean series at 5.4-5.7 yr (PREREG_ocean_54_57.md, script 99i_ocean_54_57.R, log out/ocean_54_57_log.txt)
Run 2026-12-02. 13 series (12 ERSST regions + global), 1870-2026 (n = 1882 months after high-pass), 1000 AR(p) surrogates each.

**Decision by the preregistered rule: no evidence in either part.**

## O1: line at 5.4-5.7 yr in the ocean series
- Significant (p < 0.05, unadjusted): **NPAC** (R = 9.5, p = 0.004) and **NINO34** (R = 6.7, p = 0.019). All other 11 series p > 0.12.
- Control bands 4.4-4.7 and 6.4-6.8 yr: 0 of 13 significant in both.
- Holm-adjusted smallest p over the 13 series: **0.052**. The rule (< 0.05) is missed narrowly; the "T more often significant than controls" part is met (2 > 0, 0).
- Reading: two series (North Pacific, Nino-3.4) have a peak at 5.4-5.7 yr that stands out from their neighbours and from AR(p) noise, but the evidence is borderline after correcting for 13 series, and the AR(p) null is a generous model for ENSO-type spectra.

## O2: link with the solar 5.0-6.2 yr band
- p < 0.05 unadjusted: **WPWP** (max|r| 0.71, p 0.027, lag +18 months, halves -0.59/-0.76) and **SWPAC** (0.77, p 0.017, lag +24 months = edge of the search window, halves -0.71/-0.82). Both stable in sign.
- Holm-adjusted minimum p: 0.22. Red Sea p = 0.059. All others p > 0.12.
- Reading: two neighbouring western-Pacific series with a negative correlation and a long lag; not significant after correcting for 13 correlated series; the best lag of SWPAC sits at the search limit.

## Limits
- 13 series are not independent; Holm is conservative for correlated tests but the count k is not binomial.
- The band 5.0-6.2 yr holds only about 25 cycles in 157 yr, so large chance correlations occur (null handles it).
- Sun and ocean overlap only 1870-2026; ENSO has broad power in 3-7 yr.
- No causal statement. The result tells nothing about eigen-oscillation versus forcing.
