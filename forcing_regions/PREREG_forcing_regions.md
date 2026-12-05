# Pre-registration: does the forcing-based oscillation of the Mediterranean (forcing_split) appear in the other ocean regions, and with an SST product that is not gap-filled? -- written 2026-12-05 before any region other than MED, GOM and WPWP had been run with forcing-based trends

Background. `forcing_split` (RESULTS_forcing_split.md) found a 74-yr sinusoid in the Mediterranean annual SST when the trend comes from the AR6 forcing (p < 0.001 under AR(1) noise, 0.018 under ARMA(1,1) noise, 0.041 without the data before 1880), and none in the global mean. Two things are open: (A) is it Mediterranean only, or common to other regions (and then with which period and phase: Siegfried's question whether basins have different "eigenfrequencies"), (B) does it depend on ERSST's gap filling?
What I had seen before writing this: the regional results WITHOUT forcing trend (regional/RESULTS.md: MED best period 73.9 yr, GOM 80.1, WPWP none; the AMV proxy about 80 yr). I have not seen forcing-based results for any region except MED (and global).
Rule from the user (memory feedback_measured-data-only): measured data only. ERSST is a statistical reconstruction of SST measurements; HadSST4 unfilled is closer to the measurements. AR6 aerosol, volcanic and solar columns are estimates (F3 labelled).

## Part A: all 12 ERSSTv6 regions
Data (fixed): `data/regional_monthly_ersst.csv` (12 regions: NINO34, WPWP, SCS, SWPAC, TIND, MED, GOM, NWPAC, NPAC, NATL_SUBPOLAR, NATL_SUBTROP, REDSEA); annual means (only years with 12 months), 1850-2019. Forcing: AR6 ERF 1750-2019, F1 (CO2), F2 (CO2+CH4+N2O+other well-mixed GHG; primary), F3 (total; check). Sensitivity window 1880-2019.
Model (fixed, identical to forcing_split after Amendment 2): M1 = a + beta * x(tau) with x the forcing convolved with an exponential memory, tau searched on 0-60 yr in M1 and then held fixed; M2 = M1 + one sinusoid, period 40-120 yr in 1-yr steps; Prais-Winsten AR(1) GLS; dAIC counted with +2 for the period only. Last maximum, amplitude and tau reported.
Nulls (fixed): N1 = M1 fit + AR(1) surrogates, 1000 draws (set.seed(2026 + region index)); N2 = M1 fit + ARMA(1,1) surrogates with coefficients fitted by maximum likelihood to the M1 residuals (conservative, because those residuals still contain the wave), 500 draws; p = (number of null dAIC >= observed + 1) / (draws + 1). N1 for F1 and F2; N2 for F2 only; F3 only dAIC.
Rules:
- A1 "a 65-90 yr line in region R": best period of F2 in 65-90 yr AND Holm-adjusted p < 0.05 (Holm over the 12 regions, separately for N1 and N2) under BOTH N1 and N2, and the same holds for F1 under N1.
- A2 "common line" (only if >= 2 regions pass A1): the years of the last maximum of the passing regions span <= 15 yr and the best periods span <= 15 yr. Otherwise "not common (region specific)".
- A3 Descriptive only (no rule): table of all 12 regions: best period, dAIC, p(N1), p(N2), amplitude, last maximum, tau, beta; correlation of the 12 regions' M1 residuals with MED (r), so the reader sees whether regions are independent evidence.
Decision wording: A1 and A2 pass/fail as stated; nothing else is called a result.

## Part B: HadSST 4.2.0.0 "actuals" median, 5 degree, NOT gap-filled (file thermostat/data/HadSST.4.2.0.0_actuals_median.nc)
Region mean (fixed): area-weighted (cos latitude) mean over the 5-degree cells whose centre lies inside the region box of `regional/R/regional_lib.R` (same box as ERSST). Anomalies per cell and calendar month against 1961-1990; a cell-month needs >= 20 valid baseline years, otherwise the cell is dropped. Monthly region value needs >= 50 % of the box's retained cells valid; annual value needs >= 10 valid months. Region eligible if it has >= 3 retained cells AND valid annual values in >= 90 % of 1880-2019 (missing years dropped by the GLS code only if the first and last year are valid; no interpolation). Window 1880-2019 only (before 1880 HadSST4 coverage is too thin).
Test: same model as part A, F2 and F1, N1 (1000 draws) and N2 (500 draws), for the eligible regions; additionally ERSST of the SAME window 1880-2019 for the same region.
Rule B1 "independent of gap filling" for a region that passed A1 and is eligible: HadSST4 best period in 65-90 yr and p < 0.05 under N1 AND N2 (no Holm: at most a few regions, stated). B2 "agrees with ERSST" if best periods differ by <= 8 yr and last-maximum years by <= 15 yr (description if B1 fails).
If no region passing A1 is eligible, B is reported as "not testable".

## Limits fixed in advance
- Two cycles of a 75-yr line in 170 yr: periods of 74 and 80 yr are not separable (resolution about 20 %); "different eigenfrequencies" cannot be decided from these data; A2 only asks whether regions are compatible with ONE period and phase.
- Regions are not independent (shared forcing, shared atmosphere/ocean circulation); passing regions are not independent confirmations.
- Same forcing record for all regions (global), free scale beta per region.
- The 1940-1975 cool phase can be aerosol cooling (F1/F2 leave it in the residual; F3 uses estimated aerosols). A line under F1/F2 is not an ocean oscillation proof.
- Part B uses a coarse grid with few cells for small regions (MED, REDSEA); noise from few cells may enlarge or hide the line.
- No causal statement. Negative results will be reported as such. No tests are added after seeing results; any later correction becomes a dated amendment.
- Prediction I (Claude) consider likely, written before looking: A1 passes for MED and GOM and probably NATL_SUBTROP; fails for the Pacific regions and for REDSEA; A2 is borderline; B: MED eligible with few cells and only weakly significant.
