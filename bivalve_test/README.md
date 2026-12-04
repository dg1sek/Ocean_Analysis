# bivalve_test: shell chronology (Arctica islandica, North Icelandic Shelf) as a test of the 65-80 yr line (28 Nov 2026)
Start (working directory does not matter, see the table below): `Rscript bivalve_test/95_bivalve.R`. Data included (Butler et al. 2013, NOAA NCEI). The ERSST file (`data/ersst.v6.sst.mnmean.nc`, download script in `regional_test`) is needed only for the SST comparison B3.
Design: PREREG_bivalve.md. Results: RESULTS_bivalve.md.

## Reihenfolge der Skripte / order of the scripts (Stand 2026-12-04)
Jedes Skript lässt sich aus **jedem Ordner innerhalb des Projekts** starten (`Rscript <Ordner>/<Skript>`, oder in RStudio bei geöffnetem Projekt *Source*): alle Dateipfade laufen über `here::here()` (Projektwurzel = Ordner mit der Datei `.here`; das Paket `here` muss installiert sein). Ein `setwd()` ist nicht nötig. Fehlt eine Vorstufe, bricht das Skript mit der Meldung „Datei fehlt … zuerst … ausführen“ ab.

| Skript | Liest | Vorher |
|---|---|---|
| `95_bivalve.R` | `data/butler2013-*.txt`; Teil B3: ERSST-Datei | nichts |
| `96_proxies.R` | `data/mette2021.txt`, `data/gray2004.txt`, `data/regional_monthly_ersst.csv` | nichts |

_ERSST-Datei = `data/ersst.v6.sst.mnmean.nc`, nicht im Repo; Download mit `Rscript regional_test/00_download_ersst.R` (liegt dann in `regional_test/data/` und wird von den anderen Ordnern dort gefunden)._
