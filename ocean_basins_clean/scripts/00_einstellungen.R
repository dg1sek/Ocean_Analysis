# 00_einstellungen.R -- gemeinsame Einstellungen; wird von jedem Skript mit source() geladen (nur Einstellungen und Funktionen, keine Ergebnisse).
# Pakete: tidyverse (Tabellen und Grafik), Rssa (SSA), minpack.lm (nichtlineare Anpassung), itsmr
# (Jahresgang entfernen).
suppressMessages({
  library(tidyverse)
  library(Rssa)
  library(minpack.lm)
  library(itsmr)
})
# Alle Funktionsdateien aus dem Ordner R laden. Die Funktionen selbst tun beim Laden nichts.
for (f in list.files(here::here("ocean_basins_clean", "R"), pattern = "\\.R$", full.names = TRUE)) source(f)
# Zentrale Einstellungen. daten_ordner: wo regional_monthly_ersst.csv und die Sonnenflecken liegen
# (änderbar über die Umgebungsvariable OCEAN_DATEN). region: welche Region analysiert wird (MED =
# Mittelmeer).
# perioden_scan: Perioden, die gescannt werden (70 bis 85 Jahre in 0,1-Schritten). ssa_fenster_a und
# _b: die zwei Fensterlängen der SSA (a = ein Drittel der Reihenlänge, b = 600 Monate = 50 Jahre).
einstellung <- list(
    daten_ordner   = Sys.getenv("OCEAN_DATEN", here::here("ocean_basins_clean", "data")),
      # enthaelt regional_monthly_ersst.csv und solar/SN_d_tot_V2.0.csv
    region         = "MED",
    perioden_scan  = seq(70, 85, by = 0.1),                     # wie im Original
    ssa_fenster_a  = NULL,                                      # NULL = floor(N/3), wie im Original
    ssa_fenster_b  = 600                                        # 50 Jahre (Alfs zweite Zerlegung)
)
# Ordner für Ergebnisse (out) und Abbildungen (abb) anlegen, falls nötig.
dir.create(here::here("ocean_basins_clean", "out"), showWarnings = FALSE)
dir.create(here::here("ocean_basins_clean", "abb"), showWarnings = FALSE)
