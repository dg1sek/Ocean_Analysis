# harmonic_test: forecast test of the harmonic line and SSA window length (27 Nov 2026)
Runs from this folder: `Rscript 70_oos_forecast.R`, `Rscript 71_ssa_windows.R` (data included; Rssa needed for the second).
Design: PREREG_oos_ssa.md. Results: RESULTS_oos_ssa.md.

## Data not in this repository
The daily sunspot file `data/solar/SN_d_tot_V2.0.csv` (used by `99a_alf_chain.R`) is not redistributed (SILSO, CC BY-NC 4.0). Download it from https://www.sidc.be/SILSO/datafiles ("Daily total sunspot number") and put it at `harmonic_test/data/solar/SN_d_tot_V2.0.csv`. Intermediate `.rds` caches are rebuilt by the scripts.

## Reihenfolge der Skripte / order of the scripts (Stand 2026-12-02)
Jedes Skript lässt sich aus **jedem Ordner innerhalb des Projekts** starten (`Rscript <Ordner>/<Skript>`, oder in RStudio bei geöffnetem Projekt *Source*): alle Dateipfade laufen über `here::here()` (Paket `here`). Projektwurzel ist der Ordner mit der Datei `.here` (oder `*.Rproj`), also der oberste Ordner des Repos; Voraussetzung ist, dass die Ordnerstruktur des Repos erhalten bleibt (`harmonic_test/`, `sahara/`, … nebeneinander). Ein `setwd()` ist nicht nötig, und das R-Environment muss nicht geleert oder geschont werden: Kein Skript braucht Objekte aus dem Environment eines anderen; Übergaben laufen **nur über Dateien in `out/`**. Zu jedem Skript steht im Kopf, was es liest, was es erzeugt und was vorher laufen muss; fehlt eine nötige Datei, bricht es sofort mit einem Hinweis ab.

| Skript | Liest | Erzeugt | Vorher |
|---|---|---|---|
| `70_oos_forecast.R`, `71_ssa_windows.R`, `72_oos_richards.R`, `80_richards_replica.R`, `97_simulation.R`, `98_ssa_residuals.R` | `data/*.csv` | `out/*` | nichts |
| **`99a_alf_chain.R`** | `data/regional_monthly_ersst.csv`, `data/solar/SN_d_tot_V2.0.csv` (SILSO) | `out/alf_chain.rds`, **`out/knots.rds`**, `out/alf_chain_scan.csv` | nichts |
| `99b`, `99c`, `99d`, `99e`, `99f` | `out/alf_chain.rds` | siehe Skriptkopf | **99a** |
| `99g_resid_chain.R` | `out/alf_chain.rds`, `out/knots.rds` | `out/resid_*.csv` | **99a** |
| `99h_solar_ssa.R`, `99i_ocean_54_57.R` | `data/*.csv`, SILSO | `out/*log.txt` | nichts |

Änderung 2026-12-02: `99a` speichert jetzt auch `out/knots.rds`. Bisher fehlte dieser Schritt im Skript (die Datei war von Hand erzeugt worden), und `99g` brach ohne sie ab.
