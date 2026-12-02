# longrecord: longer / independent data for the ~75-yr line (Q11, Q12, hindcast)

Rules before computing: `PREREG_*.md`. Results: `RESULTS_*.md`. Logs: `out/*_log.txt`. Scripts run in order 110, 111, 112 from the `longrecord/` folder.

| Question | Script | Result file |
|---|---|---|
| Q11: tree-ring North Atlantic reconstruction 1567-1990 (Gray et al. 2004) | `110_gray_amo.R` | `RESULTS_longrecord.md` |
| Q12: phase consistency of several series (I/Q demodulation) | `111_multichannel.R` | `RESULTS_multichannel.md` |
| Q13: blind hindcast from cutoffs 1960/1975/1990 | `112_hindcast.R` | `RESULTS_hindcast.md` |

Data in `data/` (small, public NOAA files): `amo-gray2004.txt` (NOAA NCEI paleoclimatology, Gray et al. 2004, GRL 31, L12205), `amon.us.data` and `amon.us.long.data` (NOAA PSL AMO index). The `.rds` result objects are not included; the scripts recreate them.
Sunspot data (SILSO) are NOT included; see `harmonic_test/README.md`.
