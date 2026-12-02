# 00_einstellungen.R -- gemeinsame Einstellungen; wird von jedem Skript mit source() geladen (nur Einstellungen und Funktionen, keine Ergebnisse).
suppressMessages({
  library(tidyverse)
  library(Rssa)
  library(minpack.lm)
  library(itsmr)
    })
for (f in list.files(here::here("ocean_basins_clean", "R"), pattern = "\\.R$", full.names = TRUE)) source(f)
einstellung <- list(
    daten_ordner   = Sys.getenv("OCEAN_DATEN", here::here("ocean_basins_clean", "data")),
      # enthaelt regional_monthly_ersst.csv und solar/SN_d_tot_V2.0.csv
    region         = "MED",
    perioden_scan  = seq(70, 85, by = 0.1),                     # wie im Original
    ssa_fenster_a  = NULL,                                      # NULL = floor(N/3), wie im Original
    ssa_fenster_b  = 600                                        # 50 Jahre (Alfs zweite Zerlegung)
)
dir.create(here::here("ocean_basins_clean", "out"), showWarnings = FALSE)
dir.create(here::here("ocean_basins_clean", "abb"), showWarnings = FALSE)
