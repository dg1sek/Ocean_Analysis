# forcing_regions: does the forcing-based oscillation appear in other ocean regions, and with a gap-free product?

Follow-up to `forcing_split`. Part A repeats the Mediterranean test (trend from the AR6 forcing plus one sinusoid, AR(1) and ARMA(1,1) noise nulls, Holm over 12 regions) for all 12 ERSSTv6 regions; part B repeats it with HadSST 4.2 "actuals" (5 degree, not gap-filled). Rules in `PREREG_forcing_regions.md` (written before computing), numbers and reading in `RESULTS_forcing_regions.md`.

Short answer: by the strict pre-registered rule no region passes (ARMA(1,1) noise plus Holm over 12 regions is demanding). Descriptively, the Mediterranean, Gulf of Mexico, subtropical North Atlantic and Red Sea share a 74-80-yr period with maxima around 1944-1947; none in the tropical Pacific or Indian Ocean; HadSST4 reproduces the Mediterranean, subtropical North Atlantic and Red Sea results. The four regions are correlated (r about 0.5), so this is one pattern, not four confirmations.

Files: `10_regions.R` (part A, about 30 min, 8 cores), `20_hadsst4.R` (part B, after A), `R/forcing_lib.R` (functions copied from `forcing_split/10_forcing_split.R`), `R/alf_tools.R`, `data/` (AR6 ERF, regional ERSSTv6 series), `out/` (tables, logs).
Not included: `HadSST.4.2.0.0_actuals_median.nc` (Met Office Hadley Centre, https://www.metoffice.gov.uk/hadobs/hadsst4/data/download.html); put it in `forcing_regions/data/` (or keep `thermostat_test/data/`, the script searches both after you adapt the path).
Run from this folder: `Rscript 10_regions.R`, then `Rscript 20_hadsst4.R`. Packages: `parallel`, `ncdf4`.
