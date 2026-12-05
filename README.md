# Ocean_Analysis (Siegfried's fork): independent checks of the SST paper

**The paper and the main code live in Alf Loeffler's repository: <https://github.com/aloes2512/Ocean_Analysis>.**
This fork only holds supporting analyses that were written to test and extend that paper. Nothing here replaces
the paper's own code; the fork is kept in step with Alf's `master`, and the extra folders can be merged there if Alf wants them.

## What the paper is about

Alf's manuscript, *Modelling Solar-Locked Natural Variability in Global Ocean SST Anomalies (1850–2026)* (`Ocean_Analysis.qmd`),
asks whether the global sea surface temperature (ERSSTv6) can be split into

- a slow anthropogenic trend (a Richards/logistic growth curve), and
- natural oscillations tied to the sun (a spline with knots at the sunspot minima, filtered, then singular spectrum
  analysis and ESPRIT on the oscillating pairs).

This fork asks the next question: **do the oscillations survive independent tests?** The tests use different
data (coral and reconstruction records, other regions), different methods (maximum-likelihood sinusoid fits with
autocorrelated errors, surrogate-data significance, SSA, FFT) and a statistical null (red-noise surrogates).
The work was done jointly with Claude (Anthropic) and is meant as a transparent second pair of eyes, not as a verdict.

## What is in this fork

| Folder | Question | R code does |
|---|---|---|
| [`coral_test/`](coral_test/) | Is the ~20-yr line in global SST paced by an external clock (lunar nodal 18.6 yr, solar Hale cycle ~22 yr) or is it internal variability? A thermometer record of 176 yr cannot separate these; coral records of several centuries can. | Loads coral Sr/Ca and δ18O records (NOAA NCEI Paleoclimatology), fits the ~20-yr line in sliding windows and checks whether period and phase stay fixed. Figures: spectra, wavelet, sliding period/phase. |
| [`regional_test/`](regional_test/) | Does a *regional* analysis (Mediterranean and others, where sun angle and noise differ) confirm or weaken the global findings? | Screens 12 candidate regions by criteria fixed beforehand, then runs Alf's methods (ML sinusoid scan with AIC, SSA, FFT with 4 components, spline-at-solar-minima chain, sunspot regression, proxy check) for three regions: Mediterranean, Gulf of Mexico, western Pacific warm pool. |
| [`thermostat_test/`](thermostat_test/) | Is there a warm-water ceiling ("tropical thermostat") in tropical SST? Six-step plan; steps 0-3 done (no thermostat signature in ERSSTv6, OISST v2, HadSST4 or in NCEP reanalysis fluxes); step 4 judged pointless. | Pre-registered per-cell test on three SST products (warming rate against starting SST, upper-tail quantiles, area above 27-30 C) plus a heat-flux test (net flux against SST in warm and cool cells). |
| [`latitude_test/`](latitude_test/) | Does the 70-80 yr line and the eruption response depend on latitude (Alf, 23 Nov)? | Ocean-only ERSSTv6 latitude bands: ML sinusoid scan with surrogate null, eruption event study per band. Runs from its own folder. |
| [`volcano_test/`](volcano_test/) | What do volcanic eruptions say about how fast the upper ocean responds, and could the Sun produce the 80-yr line? | Event study of six eruptions with placebo test, one-box response model, AR6 conversion factor check, energy argument for a solar 60-120 yr line. Runs from its own folder with the data included. |
| [`bivalve_test/`](bivalve_test/) | Does a 1,357-yr shell chronology (Arctica islandica, North Icelandic Shelf) show the 65-80 yr line? | Own RCS chronology from the raw increments (NOAA NCEI), ML sinusoid scan with AR(1) surrogates in the full series and two halves, link to ERSST. Runs from its own folder with the data included. |
| [`sealevel_test/`](sealevel_test/) | Do tide gauges (Brest, Trieste, Genova, Marseille) independently show the 70-80 yr line? | PSMSL annual sea level: ML/OLS sinusoid scan with AR(1) surrogates (gap-aware), forecast test, phase at 75 yr compared with ERSST. Runs from its own folder with the data included. |
| [`harmonic_test/`](harmonic_test/) | Does the 60-100 yr harmonic forecast better than a plain trend, and how does the SSA window length change the component separation (Alf, 27 Nov)? | Forecast from cut-off years 1950/1975/2000 against AR(1) surrogates; SSA with window lengths N/2 to 40 yr and w-correlation. Runs from its own folder with the data included. |
| [`sahara/`](sahara/) | Is the Sahara getting greener (news item, Nov 2026), and do Alf's themes (75.8-yr line, solar link) show up in Sahel rain? | Pre-registered tests of CHIRPS/GPCC rain trends, link between Sahel rain and Mediterranean/Atlantic SST, the fixed 75.8-yr sinusoid in Sahel rain, MODIS NDVI trends in the Sahel and southern Sahara, and (in progress) length of the rain and vegetation season. **Input data are not in the repository, see "Data not in the repository" below.** |
| [`eof_test/`](eof_test/) | What are the dominant modes of the ocean SST field, and which one carries the 70-80 yr line (Alf, 27 Nov)? | EOF/PCA of ERSSTv6 annual means with North's rule, ML sinusoid scan with AR(1) null on each PC, per-cell line amplitude map, lagged PC cross-correlations. Needs the ERSST file (download script in `regional_test`). |
| [`slope_test/`](slope_test/) | Does the slope of the SST curve fall (Alf, 27 Nov)? | Quadratic trend plus ML sinusoid on global, MED, GOM, WPWP; acceleration with block bootstrap, 30-yr window slopes, size and phase of the sinusoid's own slope. Runs from its own folder with the data included. |
| [`stations_long/`](stations_long/) | Do long *measured* European station records (24 GHCN-M stations, Central England, Uppsala) show Alf's 75.8-yr line? | Pre-registered ML sinusoid scan and fixed-phase test with AR(1) surrogates; result: no robust line; the Central England effect sits in the diary-based years before 1744. Land air temperature, not SST. |
| [`forcing_split/`](forcing_split/) | If the trend is taken from the AR6 forcing instead of from the series, does the oscillation survive, does the temperature converge, is Alf's ceiling K determined? | Forcing model with one-box memory, sinusoid test against AR(1) and longer-memory noise, equilibrium estimate, Richards ceiling profile, 20-yr forecast test; two independent reviews and a dated correction (Amendment 2). Result: Mediterranean 74-yr line stays (p 0.02-0.05 under stricter noise), none globally, K not determined. |
| [`forcing_regions/`](forcing_regions/) | Does the forcing-based oscillation of the Mediterranean appear in the other 11 ERSSTv6 regions, and with the gap-free HadSST4? | Same test as `forcing_split` for 12 regions with AR(1) and ARMA(1,1) nulls and Holm; HadSST4 check. Result: no region passes the strict rule; descriptively MED, GOM, subtropical North Atlantic and Red Sea share a 74-80-yr period (maxima 1944-1947), none in the tropical Pacific or Indian Ocean. |

Each folder has its own `README.md` (what was done, how to re-run) and a results file with all numbers
(`coral_test/manuscript_section.md`, `regional_test/RESULTS.md`).

### Where the R code is used

- `regional_test/R/alf_tools.R`: reusable functions: `sin_scan` (ML sinusoid fit over periods 4–150 yr), `null_scan` and `null_scan_pl` (AR(1) and power-law surrogates for the significance of the best period), `ssa_periods`, `fft_top`, `knot_chain`, `solar_lag_fit`.
- `regional_test/R/regional_lib.R`: region boxes, ERSSTv6 loading, area-weighted regional anomalies against the 1991–2020 climatology, top-of-atmosphere insolation.
- `regional_test/10_…13_*.R`: screening, proxy export, the per-region analysis (`Rscript 12_regional_analysis.R MED`), and the check of the ~80-yr line against an Atlantic multidecadal index.
- `coral_test/A2_*.R`: loading (`A2_load`), library (`A2_lib`), run (`A2_run`) and post-processing (`A2_post`) of the coral experiment.
- `scripts/` and `methods_archive/` are Alf's original scripts and are not modified here.

## Headline results so far (details and caveats in the folders)

- A line of 74–80 yr (0.2–0.3 K) is found by the maximum-likelihood fit in the Mediterranean and the Gulf of Mexico, not in the warm pool; SSA of the annual series finds the same line.
- The spline-at-solar-minima-minus-LOESS curve is effectively a band-pass filter (gain 0.01 at 85 yr, about 0.5 at 22–24 yr), so the ~85-yr cycle cannot appear in it, and 22–24 yr periods also appear for random knots.
- No region shows a significant regression on the sunspot number; the 80-yr line coincides with an Atlantic multidecadal index, and one coral record does not confirm it.
- Sahel rain has risen since the 1980s drought and MODIS NDVI shows Sahel greening (+0.02 per decade, tied to the rain); the southern Sahara (18-24N) shows no greening in August/September (`sahara/RESULTS_sahara.md`). A fixed 75.8-yr sinusoid explains 26 % of Sahel rain 1901-2019, exploratory only (1.6 cycles).
- Limits: ERSSTv6 is statistically filled before about 1900, the noise model at 60–100 yr is uncertain, and the Mediterranean and Gulf of Mexico are not independent.

## Running it

R 4.x with `terra`, `ncdf4`, `Rssa`. ERSSTv6 (86 MB) is downloaded by `regional_test/00_download_ersst.R`; small proxy files are included.
Scripts use relative paths and are run from inside their folder.

## Data not in the repository (licences / size) and how to get it

Several experiments need input data that are **not redistributed here**. Scripts expect them in the folder named below (git-ignored `data/` subfolders).

| Data | Used by | Where to get it |
|---|---|---|
| **MODIS Terra NDVI** (MOD13A3.061, 1 km, monthly), NASA | `sahara/102_vegetation.R`, `103_ndvi_checks.R` | NASA Earthdata via AppEEARS, see the step-by-step below |
| CHIRPS v2.0 rain (monthly 0.25 deg; daily 0.25 deg) | `sahara/100_`, `104_` | monthly: NOAA CoastWatch ERDDAP `chirps20GlobalMonthlyP05`; daily: IRI Data Library, *UCSB CHIRPS v2p0 daily-improved global 0p25* (https://iridl.ldeo.columbia.edu/SOURCES/.UCSB/.CHIRPS/.v2p0/.daily-improved/.global/.0p25). Cite Funk et al. 2015, Sci. Data 2:150066 |
| GPCC v2020 rain, 1 deg | `sahara/100_sahara.R` | https://psl.noaa.gov/data/gridded/data.gpcc.html (`full_data_monthly_v2020_1x1`) |
| SILSO daily sunspot number V2.0 (CC BY-NC 4.0) | `harmonic_test/99a_alf_chain.R`, `sahara/101_sahara_alf.R` | https://www.sidc.be/SILSO/datafiles (`SN_d_tot_V2.0.csv`) into `harmonic_test/data/solar/` |

### NASA vegetation data (Earthdata / AppEEARS): register and download

1. **Register** (free): https://urs.earthdata.nasa.gov -> "Register for a profile". Log in once and, under *Applications -> Authorized Apps*, approve **LP DAAC Data Pool** and **AppEEARS** (and, for GES DISC products such as IMERG rain, accept the GES DISC terms). Credentials belong in `~/.netrc` (`machine urs.earthdata.nasa.gov login <user> password <pw>`, `chmod 600`), never in a script or in git.
2. **Order** at https://appeears.earthdatacloud.nasa.gov -> *Extract -> Point Samples -> Start a new request*. Upload a CSV with the 741 grid points (id, latitude, longitude: every 1 deg, 12-24N, 16W-40E) or draw points; product `MOD13A3.061`, layer `_1_km_monthly_NDVI` (optional: `_1_km_monthly_pixel_reliability`); date range 2001-2025, recurring by months (e.g. 08-01 to 09-30 for August/September, 10-01 to 11-30, 12-01 to 12-31 and 01-01 to 03-31, 04-01 to 07-31 for the other months); output format CSV.
   The same order can be placed programmatically: `POST https://appeears.earthdatacloud.nasa.gov/api/task` with a bearer token from `POST /api/login` (HTTP basic auth with the Earthdata login), JSON with `task_type: "point"`, `params: {dates, layers, coordinates}`; status at `GET /api/task/<id>`, files at `GET /api/bundle/<id>` (HTTP 302 to a pre-signed link).
3. **Wait.** Our experience (29 Nov 2026, one NASA order = 741 points, 2 months of 25 years = 554 MODIS tile files): about 6 h from submit to done, of which the final step "Finalizing" took 2.5 h with the status stuck at 0 %; a request for all 12 months and a quality layer was estimated at 18+ more hours. Keep orders small, several orders can run in parallel. The result is a CSV of a few MB (34,520 rows for two months) plus a list of source granules. Fill value in the NDVI column is `-3000` (raw): drop it.
4. Save the CSV as `sahara/data/ndvi/sahara-ndvi-augsep-MOD13A3-061-results.csv` (or adjust the path at the top of `102_vegetation.R`). Cite: Didan, K. (2021) MODIS/Terra Vegetation Indices Monthly L3 Global 1 km SIN Grid V061, NASA LP DAAC, doi:10.5067/MODIS/MOD13A3.061. Please read NASA's data use policy (https://www.earthdata.nasa.gov/engage/open-data-services-software-policies/data-use-policy).

Other data in the NASA archives that fit these questions (not used yet): GPM IMERG rain (GES DISC), MODIS/VIIRS LAI and EVI (LP DAAC), sea surface temperature and sea level (PO.DAAC).

## Data sources

NOAA PSL ERSSTv6 · SILSO sunspot number V2.0 · CHIRPS v2.0 · GPCC v2020 · NASA MODIS MOD13A3.061 · NOAA NCEI Paleoclimatology coral and reconstruction records
(sites listed in `regional_test/data/proxy_sites.csv`).

## Contact

Siegfried Loeffler (fork owner) and Alf Loeffler (paper author, [aloes2512/Ocean_Analysis](https://github.com/aloes2512/Ocean_Analysis)).
