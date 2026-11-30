# Results: Sahara/Sahel rain and the ocean (run 2026-11-29; rules in PREREG_sahara.md; script 100_sahara.R; outputs in out/)

Data: CHIRPS v2 monthly 0.25 deg (stride 5 of 0.05 deg) 1981-Jan..2025-Feb, area 10-32N 17W-40E (NOAA CoastWatch ERDDAP, file not stored here, 42 MB); GPCC v2020 1 deg 1891-2019 (NOAA PSL); our ERSSTv6 regional series.

## Q1 JJAS rain trend 1981-2024 (CHIRPS), 95 % interval with AR(1) correction
| box | mean 1981-2010 (mm) | slope (mm/decade) | 95 % interval | %/decade | 1981-99 mean | 2000-24 mean |
|---|---|---|---|---|---|---|
| SAHEL 10-18N | 430 | +24.0 | 14.4 .. 33.6 | +5.6 (3.3..7.8) | 421 | 462 |
| SSAH 18-25N | 23.3 | +1.6 | 0.6 .. 2.6 | +6.8 (2.6..11.1) | 23.2 | 25.2 |
| CORE 25-32N | 5.0 | +0.35 | 0.02 .. 0.68 | +7.0 (0.3..13.6) | 5.0 | 5.4 |
All three intervals exclude 0: rain increase supported (rule met). In absolute terms the core Sahara gets about 5 mm per summer; +0.35 mm per decade is negligible. GPCC (1901-2019, Sahel 10-20N): mean 384 mm; 1950-69 424, 1982-99 343, 2000-2019 372: the rise since 1981 is largely a recovery from the 1970s-80s drought; the level is still below the 1950s-60s.

## Q2 September 2024
- Strip 27-32N 9W-8E (the CHIRPS strip stops at 32N): only 1 of 1360 cells had Sep-2024 rain above its mean annual total (max 101 mm). Rule: not seen at monthly 0.25-degree resolution in this narrow box.
- Strip 18-32N: 1.65 % of cells; largest coherent block 147 cells (about 114,000 km2) at 23.3-26.8N, 10.7W-6.2W (south-west Algeria / southern Morocco / Western Sahara border region) where September alone exceeded the cell's mean annual total; maximum ratio 1.9, maximum 743 mm in the strip. So the claim "parts ... more rain in a few days than in a normal year" is compatible with CHIRPS for a block in the south-west, not for the box 27-32N. Monthly data cannot show "a few days". (Maximum value of 743 mm not checked against station data.)

## Q3 JJAS rain against JJAS SST, 1981-2024 (CHIRPS), after removing linear trends
| rain | SST | r (detrended) | p | r (first differences) |
|---|---|---|---|---|
| SAHEL | MED | **0.57** | 6e-5 | 0.60 |
| SAHEL | NATL_SUBTROP | 0.37 | 0.013 | 0.53 |
| SAHEL | NATL_SUBPOLAR | 0.11 | 0.49 | 0.05 |
| SSAH | MED | 0.47 | 0.0012 | 0.43 |
| SSAH | NATL_SUBTROP | 0.41 | 0.0058 | 0.46 |
| SSAH | NATL_SUBPOLAR | -0.04 | 0.82 | -0.06 |
Rule (|r| > 0.4 and p < 0.05 in at least one of six): met; Bonferroni (p < 0.0083): SAHEL-MED, SSAH-MED, SSAH-NATL_SUBTROP pass. Correlation, not cause: warm Mediterranean and subtropical Atlantic summers coincide with a wet Sahel; common drivers (ENSO, AMO-like pattern, global warming pattern) are not separated.

## Q4 Long record (GPCC 1901-2019, JJAS, 10-20N)
- (a) detrended r with SST: MED 0.49 (n_eff 80, p 4e-6), NATL_SUBTROP 0.42 (p 1.4e-4), NATL_SUBPOLAR 0.36 (p 9e-4).
- (b) 60-100 yr periodogram peak of Sahel rain at 95 yr, p = 0.004 against 1000 AR(1) surrogates. **Caution:** 119 years is about 1.25 cycles of 95 yr; the AR(1) null contains no step, and the drought of the 1970s-80s is a step-like feature; this cannot be read as a stable 95-yr line.
- (c) 20-yr running means Sahel rain against NATL_SUBPOLAR: r = 0.37 (detrended 0.74), but only about 5 independent 20-yr blocks; not testable.

## Not done
Vegetation (NDVI/LAI; needs a login-protected archive), lake/water-surface data (JRC Global Surface Water), the cited papers of 2025/2026, CMIP6 projections, paleo records. The post's statement of greening is therefore untested here; rain trends are the part that can be tested without login.

## Q6 Alf's themes in the Sahel rain (run 2026-11-29; Addition 2 and the dated Amendment in PREREG_sahara.md; `101_sahara_alf.R`, `out/sahara_alf_log.txt`)
GPCC Sahel JJAS rain 1901-2019, SILSO sunspots, ERSST MED JJAS.
- **Q6a solar link:** none. Detrended Sahel rain vs annual sunspot number, lags 0-4 yr: r between -0.15 and -0.01, p 0.22-0.95.
- **Q6b 11-yr band:** none. Maximum at 11.2 yr, p = 0.956 against AR(1) surrogates.
- **Q6c fixed 75.8-yr sinus (Alf's period, not scanned) in Sahel rain:** amplitude 32 mm on a mean of 384 mm, 26.2 % of the variance, AIC gain 32.2, p < 0.001 against AR(1) surrogates at the fixed period. Same fit to MED JJAS SST: amplitude 0.39 K, 39.3 %, gain 55.5. The fitted maxima are 6.6 yr apart (Sahel rain 1947, in step with MED within the pre-set 10 yr).
- **Control (after seeing Q6c, labelled in PREREG):** profile of the gain over fixed periods 40-150 yr: Sahel rain has its maximum at 75 yr (gain 32.2) with a broad plateau 70-90 yr (29-32), falling to 22 at 150 yr, below 6 at 40-50 yr. 75.8 yr ranks 1st of 45 grid periods. Look-elsewhere test (best gain in 60-100 yr): p = 0.002 against AR(1), p = 0.010 against an AR(2) null (phi 0.27/0.23). Rule "exploratory, not confirmed unless p < 0.05 and in the top 3" is met. The MED gain does not single out 75.8 yr (rises to ~60 at 100-150 yr, driven by the nonlinear warming), as found before.
- **Q6d** 20-yr running means (detrended) Sahel rain vs MED SST: r = 0.77, about 6 independent blocks: descriptive only.
Reading: the Sahel rain carries a multidecadal oscillation with a period near 75 yr that is in step with the Mediterranean (both maxima in the 1940s; this is the known Atlantic multidecadal pattern: a warm Atlantic/Mediterranean goes with a wet Sahel). It is independent of Alf's fit in the sense that the period was fixed, not fitted to the rain. Limits: 119 yr = 1.57 cycles; the wet 1950s and the dry 1970s-80s are essentially one wet-to-dry transition; GPCC is gauge-based with changing station density; four extra tests; the result is exploratory. No sun link.

## Q5 Vegetation: MODIS Terra NDVI (MOD13A3.061, 1 km), August+September mean, 2001-2025 (run 2026-11-29 night; `102_vegetation.R`, `103_ndvi_checks.R`, `out/q5_vegetation.csv`, `out/q5_series.csv`, `out/ndvi_fig.png`)
Data: AppEEARS task `sahara_ndvi_augsep` (id 374c4a87-b201-4ade-b703-b20f2c7550a0), 741 points (1-degree grid, 12-24N, 16W-40E), months Aug+Sep, NDVI only. Submitted 16:44 CET, done 22:56 CET (6 h 12 min; "Finalizing" alone 2 h 33 min after "Subsetting/Combining/Quality" ended ~20:23). Result file 7,543,180 bytes, 34,520 data rows (37,050 expected; 2,530 = 6.8 % absent), 1,060 of the present rows are the fill value (-3000 raw) and were dropped. Source: 554 MODIS tile files (12 tiles h16-h21 x v06-v07, listed in the granule list, 90 KB). 719 of 741 points have >= 80 % valid values. Pixel reliability layer not requested (amendment 16:45).
| box | n points | mean NDVI | first 5 yr -> last 5 yr | trend per decade [95 % AR(1) interval] | greening supported | points with positive slope / significantly positive / significantly negative | r with JJAS rain, detrended (n_eff 24) | share of points ever > 0.2 |
|---|---|---|---|---|---|---|---|---|
| SAHEL-V 12-18N | 395 | 0.324 | 0.307 -> 0.353 | +0.021 [+0.011, +0.031] (about +6.4 %/decade of the mean) | **yes** | 80 % / 45 % / 5 % | **+0.82** (p < 1e-4; raw 0.88) | 74 % |
| SSAH-V 18-24N | 379 | 0.096 | 0.095 -> 0.096 | +0.0005 [-0.0007, +0.0016] | **no** (flat) | 37 % / 13 % / 23 % | **-0.49** (p = 0.016; raw -0.19) | 1.6 % |
Median check SAHEL-V: +0.038/decade, lower bound +0.017 (same conclusion). Q5b rule (|r| > 0.4, p < 0.05) is formally met in both boxes, but SSAH-V has the opposite sign and a total NDVI range of only 0.094-0.098 (bare-soil level, soil-dominated; autocorrelation phi 0.47); not interpreted as vegetation response. Field significance not assessed.
Exploratory (not in PREREG): 24 points in 22-24N, 12-5W (south of the Sep-2024 rain block): NDVI Aug+Sep 0.086-0.092 in all years, September 2024 = 0.085 vs 0.090 mean 2001-23; no greening response visible, but Aug/Sep is too early for a response to September rain (expected Oct-Nov) and the grid is 1 degree.
Reading: **Sahel greening is supported** (NDVI +15 % from the first to the last five years, tied to the rain: detrended r 0.82), the **southern Sahara (18-24N) shows no greening in Aug/Sep** and has bare-soil NDVI (no point has a mean above 0.2). 2024 and 2025 are the two greenest Sahel years of the series (0.381, 0.373), 2020 and 2022 follow. Limits: 1-km single pixels on a 1-degree grid, soil-dominated NDVI, Aug/Sep only, 6.8 % of values absent; Oct-Nov (and the whole year) can be ordered later.

## Q7 Rain season from daily rain, Sahel box 10-18N, 1981-2025 (run 2026-11-30 01:15; PREREG Addition 3 + amendment; `104_season_rain.R`, `out/q7_log.txt`, `out/q7_season_box.csv`, `out/q7_trends.csv`)
Data: CHIRPS v2p0 daily-improved 0.25 deg via IRI Data Library, 10-20N 17W-40E, 1981-2025 (45 files, 624 MB, every year complete). 5,531 valid cells (mean JJAS rain >= 150 mm, 10-18N). Onset found in 91 % of cell-years (min 62 % in 1984, the only year below the 80 % rule: box value NA); cessation rule hit no 20-day dry run before 31 Dec in 0.6 % (set to day 365).
Mean season: onset day 175 (about 24 June), cessation day 291 (about 18 October), length 116 days; 10 % / 90 % of the 1 May-31 Oct rain reached at day 170 / 261.
| measure | trend, days per decade | 98.3 % interval (Bonferroni, 3 outcomes) | excludes 0 |
|---|---|---|---|
| onset | -0.2 | -1.3 .. +0.8 | no |
| **cessation** | **+1.0** | **+0.1 .. +1.9** | **yes (just)** |
| length | +1.3 | -0.1 .. +2.6 | no |
| (Q7b) day of 10 % of rain | +0.5 | -0.7 .. +1.6 | no |
| (Q7b) day of 90 % of rain | +0.5 | -0.4 .. +1.4 | no |
| (Q7b) 90 %-10 % width | 0.0 | -1.2 .. +1.2 | no |
Rule result: "shift supported" only for **cessation** (about +4.5 days over 45 years, lower bound barely above 0), not for onset or length; the threshold-free check (Q7b) shows no change of the rain distribution within the season (d90 +0.5 d/decade, n.s.). Reading: no robust change of start or length of the rain season in the Sahel box; a small late-season shift of the dry-spell cessation date that the cumulative-rain check does not confirm. Caveats: onset is found in 9 % fewer cell-years in the drier north, so the box mean mixes different cells in different years; the 20-day dry-run rule for the end is sensitive to single late showers; three outcomes tested (Bonferroni applied) plus six sensitivity rows; 1981-2025 contains the recovery from the 1980s drought, which is a step in total amount more than in timing.

## Q5b / Q8c(partial) / Q8d: October+November NDVI (run 2026-11-30 ~07:30; `105_ndvi_octnov.R`, `out/q5b_log.txt`, `out/q5b_octnov.csv`, `out/q5b_octnov_series.csv`, `out/q8c_peak_month_partial.csv`)
Data: AppEEARS task `sahara_ndvi_octnov` (id b2601446-85bc-48e5-8a12-0d3a6e1f1e08), submitted 23:33 CET 29 Nov, done 06:04 CET 30 Nov (6 h 31 min), 7,517,881 bytes, 34,520 rows (1,062 fill/missing), 664 of 741 points valid (>= 80 % of 50 values). Dec-Mar and Apr-Jul orders still running (the full-year rules Q8a/Q8b are not yet run).
- **Q5 rules re-applied to Oct/Nov (all reported):** Sahel 12-18N: mean NDVI 0.246 (Aug/Sep 0.324), trend +0.0168/decade [+0.0093, +0.0242], greening supported; detrended r with CHIRPS JJAS rain 0.82 (p < 1e-4); detrended r with the Aug/Sep index 0.89. Southern Sahara 18-24N (324 valid points): mean NDVI 0.096, trend **+0.0010/decade [+0.0002, +0.0018]: the Q5 rule ("interval above 0") is formally met**, but the effect is +0.002 NDVI in 25 years on a bare-soil level of 0.096 (first 5 yr 0.096, last 5 yr 0.098), no link with rain (detrended r 0.10, p 0.65), soil-dominated NDVI; the Aug/Sep index of the same box was flat (+0.0005, interval incl. 0), the two indices correlate 0.53 after detrending. Reported as formally met, not interpreted as vegetation; four additional tests (Aug/Sep and Oct/Nov x two boxes) and no field-significance assessment.
- **Q8c (partial; Aug-Nov only, Dec-Jul missing): month of the highest mean NDVI.** 12-14N: Aug 26 %, **Sep 68 %**, Oct 5 %, Nov 1 %; 14-16N: Sep 62 %; 16-18N: Sep 42 %, Oct 32 %, Nov 16 %; 18-24N: scattered (no season). Mean NDVI 12-18N Aug 0.319, Sep 0.330, Oct 0.272, Nov 0.220. **My expectation that the southern Sahel peaks in October is not supported: the peak is in September for 12-16N; Aug/Sep captures the maximum there**; only 16-18N (and the desert fringe) peak later in a third to a half of the points. 19 % of points 12-18N peak in Oct/Nov.
- **Q8d Sep-2024 rain block (only the part of the region on the grid: 22-24N, 12-5W, 24 points; the block is at 23-27N, so more than half of it lies north of the grid):** Oct/Nov 2024 NDVI 0.088 versus 0.091 mean of 2001-2023; z-scores median -0.94, none above 2 (max 1.14). No visible response. For comparison, over all longitudes 7 % of the 22-24N points have z > 2 in 2024. Not a test of the block itself (grid, northern part missing); a finer point set north of 24N in that block would be needed.

## Q8 Vegetation season from 12 months of NDVI vs rain season (run 2026-11-30 ~15:40; script 106_vegseason.R, log out/q8_log.txt)
Data: Dec-Mar order 2026-11-29 23:46 -> done 2026-11-30 12:08 (~12 h, 15.0 MB, 34,5xx rows x2 files), Apr-Jul order 23:46 -> done 12:21 (~12.5 h, 15.1 MB). All four files together: 207,065 rows, 12 months for every point-year. Rules as in PREREG Addition 3; implementation details fixed before the run: a point-year needs >= 10 of 12 monthly values, calendar-year curve with values at day 15 of each month, linear interpolation.
Points: 399 in 10-18N, 395 valid (>= 80 %), **225 with seasonal amplitude >= 0.1** (the rest has too little seasonal cycle, i.e. is too dry).
- **Q8a (trend per decade, 98.3 % interval), 50 % threshold:** green-up 194 (day of year, ~13 July), trend -0.5 d [-3.5, +2.6]; senescence 296 (~23 Oct), +2.3 d [-0.3, +4.8]; length 102 d, +2.7 d [-0.7, +6.1]. **No trend supported** (30 % and 70 % thresholds: same, all intervals contain 0; at 30 % only 16 of 25 years have enough valid points).
- **Q8b (detrended correlation with the rain season of Q7, 2001-2025):** green-up vs onset r = 0.81, senescence vs cessation r = 0.63, length vs length r = 0.70; all p < 0.001 and rule (|r| > 0.4, p < 0.05) met at 50 % and 70 %; at 30 % the length correlation is 0.48 but p = 0.069 (rule not met). The vegetation season follows the rain season year by year, about 20 days later for green-up (194 vs 175) and 5 days later for senescence (296 vs 291); it is shorter (102 vs 116 d).
- **Q8c (month of maximum NDVI, share of points, valid points):** 12-14N: Sep 67 %, Aug 26 %; 14-16N: Sep 60 %, Aug 27 %; 16-18N: Sep 37 % but 63 % spread over other months (many in Feb-Apr); 18-24N: April 38 % (weak winter/spring signal, amplitude small, not interpreted). 12-18N: 76.5 % peak in Aug/Sep, 82.8 % in Aug-Oct. The Aug/Sep window therefore captures the Sahel peak (the October expectation in mail 25 was wrong).
- **Q8d:** unchanged from Q5b (22-24N, 12-5W: no response in Oct/Nov 2024).
- **Reading:** Sahel greening is a level effect (higher NDVI, +0.02/decade) but the timing of the vegetation season has not shifted detectably, in agreement with the rain season (Q7: onset/length no shift; cessation +1.0 d/dec unconfirmed). Caveats: 1-2 week resolution of monthly NDVI; 225 points, not independent; vegetation-season definition conventional.
