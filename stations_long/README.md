# stations_long: is the 75.8-yr line in long measured European station records?

Question (Alf's 75.8-yr line, fixed phase from `ocean_basins_clean`): do long **measured** (not reconstructed, not modelled) air-temperature records show it? Pre-registered in `PREREG_stations_long.md` and `PREREG_stations_long_part2.md` (written before computing); all numbers in `RESULTS_stations_long.md`.

Short answer (details and limits in RESULTS): no robust 75.8-yr line in a 24-station composite (1744-2026) or in the Central England series from 1744 on; the Central England effect sits in 1659-1743, where that series is partly built from diaries and the Utrecht record, and independent series (De Bilt, Padova, Uppsala) do not reproduce it. All of these are measurements on land, not at sea.

## Files
| File | What it does |
|---|---|
| `01_select_stations.py` | Station selection by a fixed rule (lat 35-72 N, lon 15 W-40 E, first year <= 1800, >= 230 valid years) from GHCN-M v4 |
| `10_stations_analysis.R` | Main tests D1 (sinusoid scan, AR(1) surrogates), D2 (fixed period and phase), Holm, sensitivity |
| `11_post_hoc.R` | Post hoc checks (labelled as such) |
| `30_early_stations.R` | Part 2: composite of De Bilt, Padova, Uppsala 1725-1860 |
| `20_figure.R`, `40_overview_figure.R` | Figures (`out/stations_fig.png`, `out/overview_fig.png`) |
| `R/alf_tools.R` | `sin_scan`, `null_scan` (as in the other test folders) |
| `out/` | Small result tables, logs, figures. The large intermediate tables (`01_*_long.csv`, `01_djf.csv`, `01_jja.csv`, about 7 MB) are not included; `01_select_stations.py` and `10_stations_analysis.R` regenerate them |

## Data (not included, free; place under `stations_long/data/`)
- GHCN-Monthly v4.0.1 (NOAA NCEI): unadjusted `ghcnm.tavg.v4.0.1.20261203.qcu.dat` in `data/ghcn_qcu/ghcnm.v4.0.1.20261203/`, homogenised `qcf` in `data/ghcn_qcf/ghcnm.v4.0.1.20261203/`. Public domain.
- HadCET monthly mean, `data/meantemp_monthly_totals.txt` (Met Office Hadley Centre; Parker et al. 1992, Manley 1974; Open Government Licence). Cite the Met Office when you use it.
- Uppsala, `data/uppsala/x/uppsala_tm_1722_2025.dat` (SMHI; Bergstrom and Moberg 2002; spliced from neighbouring stations, see PREREG part 2). Cite SMHI when you use it.
The result tables in `out/` (annual station and CET anomalies) are derived from these sources.

Run from this folder: `python3 01_select_stations.py`, then `Rscript 10_stations_analysis.R`, `Rscript 30_early_stations.R`, `Rscript 11_post_hoc.R`, figures last. R packages as in the other folders (`alf_tools.R` needs none beyond base R and the ones the scripts load).
