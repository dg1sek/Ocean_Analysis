# eof_test: dominant modes (EOF/PCA) of the ocean SST field (27 Nov 2026)
Alf's request: principal components of the global ocean as the basis for a coupled-oscillator model.
Run: `Rscript eof_test/60_eof.R` (working directory does not matter, see the table below). It needs the ERSSTv6 file `data/ersst.v6.sst.mnmean.nc` (download with `../regional_test/00_download_ersst.R`, then copy or link it into `data/`).
Design: PREREG_eof.md. Results: RESULTS_eof.md. Tools: R/ (Alf's ML sinusoid scan, netCDF reader).

## Reihenfolge der Skripte / order of the scripts (Stand 2026-12-04)
Jedes Skript lässt sich aus **jedem Ordner innerhalb des Projekts** starten (`Rscript <Ordner>/<Skript>`, oder in RStudio bei geöffnetem Projekt *Source*): alle Dateipfade laufen über `here::here()` (Projektwurzel = Ordner mit der Datei `.here`; das Paket `here` muss installiert sein). Ein `setwd()` ist nicht nötig. Fehlt eine Vorstufe, bricht das Skript mit der Meldung „Datei fehlt … zuerst … ausführen“ ab.

| Skript | Liest | Vorher |
|---|---|---|
| `60_eof.R` | `data/regional_monthly_ersst.csv`, ERSST-Datei | `regional_test/00_download_ersst.R` (Download der ERSST-Datei) |

_ERSST-Datei = `data/ersst.v6.sst.mnmean.nc`, nicht im Repo; Download mit `Rscript regional_test/00_download_ersst.R` (liegt dann in `regional_test/data/` und wird von den anderen Ordnern dort gefunden)._
