# 01_anomalie_solartrend.R -- Eingang: Regionalreihe + Sonnenflecken. Ausgang: out/01_anomalie_solartrend.rds
# Aufgabe: Jahresgang entfernen (Anomalie), Sonnenminima bestimmen, sonnen-gekoppelten Trend (kubischer Spline) anpassen.
# Rscript scripts/01_anomalie_solartrend.R   (Arbeitsordner = ocean_basins_clean)
source(here::here("ocean_basins_clean", "scripts", "00_einstellungen.R"))
# Monatsreihe der Region lesen (Funktion in R/funktionen_daten.R) und den Jahresgang entfernen: Rest
# = Anomalie.
# Die Datei wird zuerst im Datenordner gesucht, danach in harmonic_test/data (dort liegt sie in diesem Fork).
csv <- c(file.path(einstellung$daten_ordner, "regional_monthly_ersst.csv"),
    here::here("harmonic_test", "data", "regional_monthly_ersst.csv"))
csv <- csv[file.exists(csv)][1]
if (is.na(csv)) stop("Datei fehlt: regional_monthly_ersst.csv -- aus harmonic_test/data nach ocean_basins_clean/data kopieren (oder OCEAN_DATEN setzen)")
reihe  <- lese_regionalreihe(csv, einstellung$region)
reihe$anomalie <- entferne_jahresgang(reihe$wert_roh)
# Sonnenflecken zu einer Monatsreihe der Strahlung aufbereiten (R/funktionen_solar.R). Daraus die
# Sonnenminima bestimmen (knoten).
sn <- c(file.path(einstellung$daten_ordner, "solar", "SN_d_tot_V2.0.csv"),
    here::here("harmonic_test", "data", "solar", "SN_d_tot_V2.0.csv"))
sn <- sn[file.exists(sn)][1]
if (is.na(sn)) stop("Datei fehlt: solar/SN_d_tot_V2.0.csv -- SILSO (sidc.be/SILSO, taegliche Sonnenflecken, Nutzungsbedingungen dort) laden und nach ocean_basins_clean/data/solar/ legen")
solar  <- solar_monatsreihe(sn)
knoten <- solar_knoten(solar)
# Solarer Trend: ein Spline, dessen Knoten an den Sonnenminima liegen, an die Anomalie angepasst.
# Rest (residuum_solar) = Anomalie minus Trend.
reihe$solartrend <- solarer_trend(reihe$zeit_jahr, reihe$anomalie, knoten)
reihe$residuum_solar <- reihe$anomalie - reihe$solartrend
# Kontrollausgabe: Zahl der Monate und wie viele Sonnenminima im Datenbereich liegen.
cat("Monate N =", nrow(reihe), "| Sonnenminima (Knoten):", length(knoten), "davon im Datenbereich:",
    sum(knoten > min(reihe$zeit_jahr) & knoten < max(reihe$zeit_jahr)), "\n")
# Ergebnis für Skript 02 speichern.
saveRDS(list(reihe = reihe, solar = solar, knoten = knoten), here::here("ocean_basins_clean", "out", "01_anomalie_solartrend.rds"))
