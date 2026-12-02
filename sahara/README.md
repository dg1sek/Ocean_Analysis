# sahara/ -- Sahel/Sahara rain, SST link, NDVI and Alf's themes (exploratory)

Pre-registered rules and dated amendments: `PREREG_sahara.md`; results: `RESULTS_sahara.md`; scripts `100`-`103` (R); derived result tables, logs and figures in `out/`.

**The input data are NOT in this repository** (size and the terms of use of the data providers). Get them yourself; the scripts expect them under `sahara/data/` (folder is git-ignored):

| What | Where to get it | Terms / citation |
|---|---|---|
| CHIRPS v2.0 monthly rain, 0.25 deg (1981-) | https://data.chc.ucsb.edu/products/CHIRPS-2.0/ (global monthly NetCDF) or ERDDAP dataset `chirps20GlobalMonthlyP05`; cut to lon -17..40, lat 10..32 and save as `data/chirps_sahara.nc` (variable `precip`) | free with attribution: Funk et al. 2015, Sci. Data 2:150066 |
| CHIRPS v2p0 **daily** 0.25 deg, 1981-2025 (for `104_season_rain.R`) | IRI Data Library, *UCSB CHIRPS v2p0 daily-improved global 0p25*: https://iridl.ldeo.columbia.edu/SOURCES/.UCSB/.CHIRPS/.v2p0/.daily-improved/.global/.0p25 ; one file per year, e.g. `.../.prcp/Y/10/20/RANGE/X/-17/40/RANGE/T/(1%20Jan%201985)(31%20Dec%201985)RANGEEDGES/data.nc` saved as `data/daily/chirps_d_1985.nc` (14 MB each, 45 files). The NOAA ERDDAP daily dataset is NOT usable (most years nearly empty) | as CHIRPS above |
| GPCC v2020 monthly, 1 deg (1891-2019) | https://psl.noaa.gov/data/gridded/data.gpcc.html (`full_data_monthly_v2020_1x1`); path set at the top of `100_sahara.R` | Deutscher Wetterdienst / GPCC terms, cite Schneider et al. 2022 |
| MODIS Terra monthly NDVI, MOD13A3.061, 1 km | NASA Earthdata (free login, https://urs.earthdata.nasa.gov) -> AppEEARS https://appeears.earthdatacloud.nasa.gov -> "Point Samples", product `MOD13A3.061`, layer `_1_km_monthly_NDVI`, 741 points on a 1-degree grid (12-24N, 16W-40E), recurring dates 08-01..09-30 (other months: 10-01..11-30, 12-01..12-31 + 01-01..03-31, 04-01..07-31), years 2001-2025, CSV output; save as `data/ndvi/sahara-ndvi-augsep-MOD13A3-061-results.csv` | NASA LP DAAC data use and citation policy applies (cite Didan 2021, MOD13A3 v061); redistribution of the downloaded files is left to each user's own account and terms |
| ERSST v5 regional series | `../harmonic_test/data/regional_monthly_ersst.csv` (derived, in the repository); source NOAA | public |
| SILSO sunspot numbers (for `101_sahara_alf.R`) | https://www.sidc.be/SILSO/datafiles, `SN_d_tot_V2.0.csv` | CC BY-NC 4.0 (SILSO/Royal Observatory of Belgium): not redistributed here |

Notes: one NDVI order of two months took about 6.5 hours in AppEEARS; the four-month orders (Dec-Mar and Apr-Jul, run in parallel) took about 12 hours each. Save the four files as `data/ndvi/sahara-ndvi-{augsep,octnov,decmar,aprjul}-MOD13A3-061-results.csv`; `106_vegseason.R` needs all four (Dec-Mar needs two date ranges because the range wraps the year: 12-01..12-31 and 01-01..03-31). NDVI fill value is -3000 (raw) and is dropped by the scripts. Earthdata credentials belong in `~/.netrc`, never in a script or in git.


## Added 2026-11-30: `106_vegseason.R`
Vegetation season (green-up, senescence, length) from all 12 months of NDVI, 2001-2025, compared with the rain season of `104_season_rain.R` (PREREG Addition 3, Q8). Results in `RESULTS_sahara.md` (part Q8) and `out/q8*.csv`.

## Addition 2026-12 (Q10): dense NDVI grid for the September 2024 block
`108_block2024.R`, rules in `PREREG_sahara.md` (Addition 5), results in `RESULTS_sahara.md` (section Q10), logs `out/q10_log.txt`, `out/q10c_control_years.csv`. Input: AppEEARS point samples, 0.25 deg grid, 22-28N, 12-5W, Aug-Dec 2001-2025, saved as `data/ndvi/sahara-ndvi-block2024-MOD13A3-061-results.csv` (same terms as the other NDVI files; not in this repository).
## Reihenfolge der Skripte / order of the scripts (Stand 2026-12-02)
Jedes Skript lässt sich aus **jedem Ordner innerhalb des Projekts** starten (`Rscript <Ordner>/<Skript>`, oder in RStudio bei geöffnetem Projekt *Source*): alle Dateipfade laufen über `here::here()` (Paket `here`). Projektwurzel ist der Ordner mit der Datei `.here` (oder `*.Rproj`), also der oberste Ordner des Repos; Voraussetzung ist, dass die Ordnerstruktur des Repos erhalten bleibt (`harmonic_test/`, `sahara/`, … nebeneinander). Ein `setwd()` ist nicht nötig, und das R-Environment muss nicht geleert oder geschont werden: Kein Skript braucht Objekte aus dem Environment eines anderen; Übergaben laufen **nur über Dateien in `out/`**. Im Kopf jedes Skripts steht, was es liest, erzeugt und was vorher laufen muss; fehlende Dateien führen zu einer Meldung statt zu einem unklaren Fehler.

| Skript | Liest | Vorher |
|---|---|---|
| `100_sahara.R` | `data/chirps_sahara.nc`, ERSST-CSV, GPCC | nichts |
| `101_sahara_alf.R` | ERSST-CSV, SILSO, GPCC | nichts |
| **`102_vegetation.R`** | `data/chirps_sahara.nc`, NDVI Aug/Sep | nichts, erzeugt `out/q5_series.csv` |
| `103_ndvi_checks.R` | NDVI Aug/Sep | nichts |
| **`104_season_rain.R`** | `data/daily/chirps_d_YYYY.nc` | nichts, erzeugt `out/q7_season_box.csv` |
| `105_ndvi_octnov.R` | `out/q5_series.csv` | **102** |
| `106_vegseason.R` | `out/q7_season_box.csv`, NDVI | **104** |
| `107_sahel_oscillation.R` | GPCC | nichts, erzeugt `out/q9_results.rds` (wird von `longrecord/111` gebraucht) |
| `108_block2024.R` | `data/chirps_sahara.nc`, NDVI Block 2024 | nichts |

**GPCC-Datei:** `100`, `101`, `107` lasen früher einen festen Pfad auf dem Rechner des Autors. Jetzt gilt `Sys.getenv("GPCC_FILE", "data/gpcc_v2020_1x1.nc")`: Datei dorthin legen oder `GPCC_FILE=/Pfad/zur/Datei` setzen.
