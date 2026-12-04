# sealevel_test: tide gauges as an independent test of the 70-80 yr line (28 Nov 2026)
Start (working directory does not matter, see the table below): `Rscript sealevel_test/90_sealevel.R` (pre-registered stretch version), `Rscript sealevel_test/91_sealevel_gapaware.R` (amended, gap-aware). Data included (PSMSL RLR annual, 5 stations; ERSST Mediterranean monthly).
Design: PREREG_sealevel.md. Results: RESULTS_sealevel.md.

## Reihenfolge der Skripte / order of the scripts (Stand 2026-12-04)
Jedes Skript lässt sich aus **jedem Ordner innerhalb des Projekts** starten (`Rscript <Ordner>/<Skript>`, oder in RStudio bei geöffnetem Projekt *Source*): alle Dateipfade laufen über `here::here()` (Projektwurzel = Ordner mit der Datei `.here`; das Paket `here` muss installiert sein). Ein `setwd()` ist nicht nötig. Fehlt eine Vorstufe, bricht das Skript mit der Meldung „Datei fehlt … zuerst … ausführen“ ab.

| Skript | Liest | Vorher |
|---|---|---|
| `90_sealevel.R` | `data/psmsl_rlr_annual.csv`, `data/regional_monthly_ersst.csv` | nichts |
| `91_sealevel_gapaware.R` | dieselben | nichts |
| `92_sealevel_depth.R` | dieselben | nichts |
