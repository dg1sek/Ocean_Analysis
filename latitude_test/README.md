# latitude_test: does the 70-80 yr line and the response to eruptions depend on latitude?

Prompted by Alf's mail of 23 Nov 2026 (oscillations of the ocean depend on latitude; singular events can be quantified from the ERSST 2-degree grid).
Ocean-only ERSSTv6, six 20-degree latitude bands from 60S to 60N. Results: `RESULTS_latitude.md`. Design fixed beforehand: `PREREG_latitude.md`.

How to run (R 4.x, RStudio; the working directory does not matter, see the table below): `source("41_latitude_sinus_scan.R")` and `source("40_latitude_events.R")`. The monthly band series are included in `data/`
(`latband_monthly_ersst.csv`), so no download is needed. `39_make_latbands.R` rebuilds that file from the ERSSTv6 grid (86 MB, see `../regional_test/00_download_ersst.R`; packages `terra`, `ncdf4`).
`R/alf_tools.R` holds Alf's analysis steps as functions (same file as in `regional_test`).

## Reihenfolge der Skripte / order of the scripts (Stand 2026-12-04)
Jedes Skript lässt sich aus **jedem Ordner innerhalb des Projekts** starten (`Rscript <Ordner>/<Skript>`, oder in RStudio bei geöffnetem Projekt *Source*): alle Dateipfade laufen über `here::here()` (Projektwurzel = Ordner mit der Datei `.here`; das Paket `here` muss installiert sein). Ein `setwd()` ist nicht nötig. Fehlt eine Vorstufe, bricht das Skript mit der Meldung „Datei fehlt … zuerst … ausführen“ ab.

| Skript | Liest | Vorher |
|---|---|---|
| `39_make_latbands.R` | ERSST-Datei | `regional_test/00_download_ersst.R`; erzeugt `data/latband_monthly_ersst.csv` (liegt schon im Repo) |
| `40_latitude_events.R` | `data/latband_monthly_ersst.csv`, `data/nino34.long.anom.data`, `data/ar6_volcanic_sAOD_monthly_1850-2019.csv` | nichts (Daten im Repo) |
| `41_latitude_sinus_scan.R` | `data/latband_monthly_ersst.csv` | nichts (Daten im Repo) |

_ERSST-Datei = `data/ersst.v6.sst.mnmean.nc`, nicht im Repo; Download mit `Rscript regional_test/00_download_ersst.R` (liegt dann in `regional_test/data/` und wird von den anderen Ordnern dort gefunden)._
