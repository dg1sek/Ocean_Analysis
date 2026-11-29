# harmonic_test: forecast test of the harmonic line and SSA window length (27 Nov 2026)
Runs from this folder: `Rscript 70_oos_forecast.R`, `Rscript 71_ssa_windows.R` (data included; Rssa needed for the second).
Design: PREREG_oos_ssa.md. Results: RESULTS_oos_ssa.md.

## Data not in this repository
The daily sunspot file `data/solar/SN_d_tot_V2.0.csv` (used by `99a_alf_chain.R`) is not redistributed (SILSO, CC BY-NC 4.0). Download it from https://www.sidc.be/SILSO/datafiles ("Daily total sunspot number") and put it at `harmonic_test/data/solar/SN_d_tot_V2.0.csv`. Intermediate `.rds` caches are rebuilt by the scripts.
