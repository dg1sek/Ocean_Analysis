# slope_test: does the SST slope fall? (27 Nov 2026)
Alf's question: examine the slope, not only the level. Start (working directory does not matter, see the table below): `Rscript slope_test/50_slope.R`, then `51_sinus_phase.R`; data included.
Design: PREREG_slope.md. Results: RESULTS_slope.md. Tools: R/alf_tools.R (Alf's ML sinusoid scan).

## Reihenfolge der Skripte / order of the scripts (Stand 2026-12-04)
Jedes Skript lässt sich aus **jedem Ordner innerhalb des Projekts** starten (`Rscript <Ordner>/<Skript>`, oder in RStudio bei geöffnetem Projekt *Source*): alle Dateipfade laufen über `here::here()` (Projektwurzel = Ordner mit der Datei `.here`; das Paket `here` muss installiert sein). Ein `setwd()` ist nicht nötig. Fehlt eine Vorstufe, bricht das Skript mit der Meldung „Datei fehlt … zuerst … ausführen“ ab.

| Skript | Liest | Vorher |
|---|---|---|
| `50_slope.R` | `data/regional_monthly_ersst.csv`, `data/global_series.csv` | nichts |
| `51_sinus_phase.R` | dieselben | nichts |
| `52_fig_slope.R` | dieselben | nichts |
