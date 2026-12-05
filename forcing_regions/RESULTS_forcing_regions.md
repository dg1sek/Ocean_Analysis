# Results: PREREG_forcing_regions.md (run 2026-12-05; scripts 10_regions.R (part A), 20_hadsst4.R (part B); logs and tables in out/)

Abbreviations: F1 = CO2 forcing, F2 = all well-mixed greenhouse gases (primary), AR(1) = noise where each year depends on the previous one (null N1), ARMA(1,1) = noise with longer memory (null N2, conservative), dAIC = AIC improvement by the sinusoid (period counted), Holm = correction for 12 regions tested, P = best period (yr, grid 40-120), tau = memory time.

## Part A, ERSSTv6, 12 regions, 1850-2019, trend from the AR6 forcing (F2)
| region | P (yr) | dAIC | p, N1 | Holm N1 | p, N2 | Holm N2 | last max | amplitude K | r of M1 residual with MED |
|---|---|---|---|---|---|---|---|---|---|
| MED | 74 | 34.9 | 0.001 | 0.012 | 0.028 | 0.26 | 1945.7 | 0.29 | 1.00 |
| GOM | 79 | 24.6 | 0.001 | 0.012 | 0.21 | 1.0 | 1947.0 | 0.26 | 0.52 |
| NATL_SUBTROP | 80 | 20.5 | 0.001 | 0.012 | 0.020 | 0.22 | 1943.9 | 0.25 | 0.54 |
| REDSEA | 79 | 19.9 | 0.002 | 0.018 | 0.026 | 0.26 | 1945.3 | 0.27 | 0.54 |
| NATL_SUBPOLAR | 73 | 6.2 | 0.069 | 0.41 | 0.22 | 1.0 | see note | 0.28 | 0.48 |
| NPAC | 79 | 5.5 | 0.071 | 0.41 | 0.040 | 0.32 | 1951.4 | 0.25 | 0.37 |
| SWPAC | 77 | 7.7 | 0.033 | 0.23 | 0.45 | 1.0 | 1947.6 | 0.15 | 0.52 |
| SCS, TIND, NWPAC, WPWP | 120 (grid edge) | 3-9 | 0.008-0.17 | 0.06-0.47 | 0.01-0.94 | 0.17-1.0 | | | 0.34-0.47 |
| NINO34 | 70 | -4.0 | 0.92 | 0.92 | 0.86 | 1.0 | | | -0.14 |

**Pre-registered verdicts.** A1 ("a 65-90 yr line": F2 period 65-90 AND Holm < 0.05 under BOTH N1 and N2, plus the same for F1 under N1): **no region passes.** Four regions (MED, GOM, NATL_SUBTROP, REDSEA) pass the AR(1) part with Holm (0.012-0.018), none passes the ARMA(1,1) part after Holm over 12 regions (raw p 0.020-0.028 for MED, NATL_SUBTROP, REDSEA; GOM 0.21). A2 (common period and phase): not applicable (needs >= 2 regions passing A1).
Descriptive, no rule: the four regions with the AR(1) result have best periods 74-80 yr and last maxima 1944-1947 under F2. Their M1 residuals correlate with MED at r = 0.5, so they are not independent evidence. Pacific and Indian Ocean regions show no such line (best period at the grid edge 120 yr or dAIC below 9). NATL_SUBPOLAR has P 73 yr with a weak result (p 0.069).
Note on the column "last max": it is the last maximum before the end of 2019 and wraps at the end of the record. A maximum at 2015 and one at 1942 are the same phase (one period apart), so the pre-registered spread rule A2 would have been misleading near 2019; it was not applied here (no region passed A1).

## Part B, HadSST 4.2 "actuals" (5 deg, not gap-filled), 1880-2019
Eligibility (fixed rule): MED (20 cells, 96 % of years), NATL_SUBTROP (24 cells, 100 %), REDSEA (5 cells, 99 %) and TIND (60 cells, 94 %) are eligible; the other eight regions are not (too many missing years or missing first/last year).
**Pre-registered verdict.** B1/B2 apply only to regions that passed A1; none did, so **B is not testable by the rule.** For the record (descriptive, not a verdict):
| region | source | F2 P (yr) | dAIC | p, N1 | p, N2 | amplitude K |
|---|---|---|---|---|---|---|
| MED | HadSST4 | 73 | 29.9 | 0.001 | 0.044 | 0.26 |
| MED | ERSST same window | 73 | 27.1 | | | 0.26 |
| NATL_SUBTROP | HadSST4 | 72 | 15.4 | 0.003 | 0.014 | 0.23 |
| NATL_SUBTROP | ERSST same window | 75 | 18.3 | | | 0.27 |
| REDSEA | HadSST4 | 82 | 17.0 | 0.002 | 0.002 | 0.21 |
| REDSEA | ERSST same window | 79 | 16.2 | | | 0.19 |
| TIND | HadSST4 | 68 | 2.9 | 0.097 | 0.038 | 0.09 |
The line does not depend on ERSST's gap filling in these regions: HadSST4 gives nearly the same period, amplitude and phase (maximum within 3 yr after allowing for the wrap-around noted above). TIND shows no line in either product.

## What this means
- Pre-registered answer: no region passes the strict rule; the Mediterranean line is not shown to be common to other regions under the stricter noise model and Holm over 12 regions.
- Descriptive picture: four regions of the Mediterranean, Gulf of Mexico, subtropical North Atlantic and Red Sea share a 74-80-yr period with maxima around 1944-1947 (F2), none in the tropical Pacific or Indian Ocean. They are correlated (r about 0.5), so this is one pattern seen several times, not four confirmations.
- The Mediterranean and subtropical North Atlantic results survive the move to a non-filled product.
- With periods of 74 to 80 yr in a 170-yr record, the data cannot separate different basin periods (resolution about 20 %); "same period for all" is not shown, only "compatible".

## Limits
- The strict ARMA(1,1) null is conservative: its noise is fitted to residuals that still contain the wave, and Holm over 12 regions costs power. A looser reading (e.g. AR(1) only) would pass four regions; this is a post-hoc reading and is labelled as such.
- Same global forcing record for all regions, free scale per region; F1/F2 leave the 1940-1975 aerosol cooling in the residual (could mimic a wave).
- HadSST4 5-degree cells: few cells for small regions (REDSEA 5, MED 20); anomalies against 1961-1990 per cell.
- No causal statement.
