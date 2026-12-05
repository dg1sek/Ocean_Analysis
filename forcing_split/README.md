# forcing_split: trend from the forcing instead of from the series, and does the temperature converge?

Question (Siegfried and Alf): if the trend is taken from an external forcing record (IPCC AR6 effective radiative forcing) instead of being shaped by the temperature series itself, does a 70-80-yr oscillation survive in the Mediterranean (and globally), is it stable, does the temperature converge to a finite value, and is Alf's Richards ceiling K determined by the data?

Pre-registered in `PREREG_forcing_split.md` (rules before computing; Amendment 1 same day before computing; **Amendment 2 is a correction made after the first run and two independent reviews**). All numbers and the reading are in `RESULTS_forcing_split.md`.

Short answer: with F1 (CO2) or F2 (all well-mixed greenhouse gases) as trend, a 74-yr sinusoid stays in the Mediterranean (p < 0.001 under AR(1) noise, 0.018 under longer-memory ARMA(1,1) noise, 0.041 without the data before 1880); globally there is none at 65-90 yr. Its amplitude shrinks by a third with the total forcing F3, which contains estimated aerosol forcing, so the 1940-1975 cool phase can also be aerosol cooling. The warming reached so far (about 0.8-0.9 K) is determined; the warming still to come at constant forcing is not (0 to about 0.9 K), and K is not determined.

## Files
| File | What it does |
|---|---|
| `10_forcing_split.R` | All of Q1-Q4 (sinusoid test, stability, Q3a equilibrium and Q3b K profile, forecast test). Run from this folder: `Rscript 10_forcing_split.R` (about 15 min) |
| `11_holm_F2.R` | Holm correction, written after the first run (now also inside `10_forcing_split.R`) |
| `out/` | Results of the corrected run (run 2). `out_v1_2026-12-05/` is run 1, unchanged, with its script |
| `checks/` | Scripts and logs of two independent reviews (`checks/README.md`); paths made relative in this copy, run from this folder; `c1` must run before `c2`, the `.rds` it writes is not included |
| `R/` | `alf_tools.R`, `funktionen_richards.R` (Alf's Richards functions) |
| `data/` | AR6 ERF 1750-2019 (IPCC AR6 WG1, Smith et al. 2021 / Forster et al. 2021; the CO2 and greenhouse-gas columns are computed from measured concentrations, aerosol, volcanic and solar columns are estimates); regional and global ERSSTv6 annual series (NOAA, public) |

R packages: `minpack.lm`, `purrr`, `tibble`.
