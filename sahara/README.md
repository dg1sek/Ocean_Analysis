# sahara/ -- Sahel/Sahara rain, SST link, NDVI and Alf's themes (exploratory)

Pre-registered rules and dated amendments: `PREREG_sahara.md`; results: `RESULTS_sahara.md`; scripts `100`-`103` (R); derived result tables, logs and figures in `out/`.

**The input data are NOT in this repository** (size and the terms of use of the data providers). Get them yourself; the scripts expect them under `sahara/data/` (folder is git-ignored):

| What | Where to get it | Terms / citation |
|---|---|---|
| CHIRPS v2.0 monthly rain, 0.25 deg (1981-) | https://data.chc.ucsb.edu/products/CHIRPS-2.0/ (global monthly NetCDF) or ERDDAP dataset `chirps20GlobalMonthlyP05`; cut to lon -17..40, lat 10..32 and save as `data/chirps_sahara.nc` (variable `precip`) | free with attribution: Funk et al. 2015, Sci. Data 2:150066 |
| GPCC v2020 monthly, 1 deg (1891-2019) | https://psl.noaa.gov/data/gridded/data.gpcc.html (`full_data_monthly_v2020_1x1`); path set at the top of `100_sahara.R` | Deutscher Wetterdienst / GPCC terms, cite Schneider et al. 2022 |
| MODIS Terra monthly NDVI, MOD13A3.061, 1 km | NASA Earthdata (free login, https://urs.earthdata.nasa.gov) -> AppEEARS https://appeears.earthdatacloud.nasa.gov -> "Point Samples", product `MOD13A3.061`, layer `_1_km_monthly_NDVI`, 741 points on a 1-degree grid (12-24N, 16W-40E), recurring dates 08-01..09-30 (later 10-01..11-30), years 2001-2025, CSV output; save as `data/ndvi/sahara-ndvi-augsep-MOD13A3-061-results.csv` | NASA LP DAAC data use and citation policy applies (cite Didan 2021, MOD13A3 v061); redistribution of the downloaded files is left to each user's own account and terms |
| ERSST v5 regional series | `../harmonic_test/data/regional_monthly_ersst.csv` (derived, in the repository); source NOAA | public |
| SILSO sunspot numbers (for `101_sahara_alf.R`) | https://www.sidc.be/SILSO/datafiles, `SN_d_tot_V2.0.csv` | CC BY-NC 4.0 (SILSO/Royal Observatory of Belgium): not redistributed here |

Notes: the NDVI order took about 6 hours in AppEEARS (a request for all 12 months and a quality layer was estimated at 18+ more hours and cancelled). NDVI fill value is -3000 (raw) and is dropped by the scripts. Earthdata credentials belong in `~/.netrc`, never in a script or in git.
