# 01_anomalie_solartrend.R -- Eingang: Regionalreihe + Sonnenflecken. Ausgang: out/01_anomalie_solartrend.rds
# Aufgabe: Jahresgang entfernen (Anomalie), Sonnenminima bestimmen, sonnen-gekoppelten Trend (kubischer Spline) anpassen.
# Rscript scripts/01_anomalie_solartrend.R   (Arbeitsordner = ocean_basins_clean)
source(here::here("ocean_basins_clean", "scripts", "00_einstellungen.R"))
reihe  <- lese_regionalreihe(file.path(einstellung$daten_ordner, "regional_monthly_ersst.csv"),
    einstellung$region)
reihe$anomalie <- entferne_jahresgang(reihe$wert_roh)
solar  <- solar_monatsreihe(file.path(einstellung$daten_ordner, "solar", "SN_d_tot_V2.0.csv"))
knoten <- solar_knoten(solar)
reihe$solartrend <- solarer_trend(reihe$zeit_jahr, reihe$anomalie, knoten)
reihe$residuum_solar <- reihe$anomalie - reihe$solartrend
cat("Monate N =", nrow(reihe), "| Sonnenminima (Knoten):", length(knoten), "davon im Datenbereich:",
    sum(knoten > min(reihe$zeit_jahr) & knoten < max(reihe$zeit_jahr)), "\n")
saveRDS(list(reihe = reihe, solar = solar, knoten = knoten), here::here("ocean_basins_clean", "out", "01_anomalie_solartrend.rds"))
