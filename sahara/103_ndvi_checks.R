# 103_ndvi_checks.R -- EXPLORATORY (not in PREREG Q5): file facts + points near the Sep-2024 rain block (22-24N, 12W-5W)
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript sahara/103_ndvi_checks.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   data/ndvi/sahara-ndvi-augsep-MOD13A3-061-results.csv
# Erzeugt: (nur Ausgabe auf dem Bildschirm)
# Vorher auszuführen: nichts (läuft allein)
# ------------------------------------------------------------------------------------
# 103 ist eine Zusatzprüfung ohne Vorabfestlegung ("EXPLORATORY"): Dateifakten und Punkte nahe dem
# Regenblock vom September 2024. Schutzzeile: NDVI-Datei muss vorhanden sein.
for (f in c("data/ndvi/sahara-ndvi-augsep-MOD13A3-061-results.csv")) if (!file.exists(here::here("sahara", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "data/ndvi/sahara-ndvi-augsep-MOD13A3-061-results.csv" = "NDVI-Datei aus dem privaten Repo (daten/) nach data/ndvi/ kopieren"))
# Erwartung: 741 Punkte mal 25 Jahre mal 2 Monate = 37050 Zeilen. Vergleich mit der tatsächlichen
# Zahl, dazu Anzahl der Füllwerte (NDVI unter -0,2 heißt: kein Messwert).
d <- read.csv(here::here("sahara", "data", "ndvi", "sahara-ndvi-augsep-MOD13A3-061-results.csv"), check.names = FALSE)
d$ndvi <- d[["MOD13A3_061__1_km_monthly_NDVI"]]
cat("expected rows 741*25*2 =", 741*25*2, " present", nrow(d), " fill values", sum(d$ndvi <= -0.2),
    " dates:", format(range(as.Date(d$Date))), "\n")
d$ndvi[d$ndvi <= -0.2] <- NA
d$year <- as.integer(substr(d$Date, 1, 4))
d$mon <- as.integer(substr(d$Date, 6, 7))
cat("rows per month: Aug", sum(d$mon == 8), " Sep", sum(d$mon == 9),
    "; points with no rows at all:", 741 - length(unique(d$ID)), "\n")
# Punkte im Bereich 22-24 N und 12-5 W, wo im September 2024 besonders viel Regen fiel.
s <- d[d$Latitude >= 22 & d$Latitude <= 24 & d$Longitude >= -12 & d$Longitude <= -5, ]
cat("points in block region:", length(unique(s$ID)), "\n")
a <- aggregate(ndvi ~ year, s, mean)
print(round(a$ndvi, 3))
cat("Sep only 2024 vs Sep 2001-23 mean:",
    round(mean(s$ndvi[s$year == 2024 & s$mon == 9], na.rm = TRUE), 3),
    round(mean(s$ndvi[s$year < 2024 & s$mon == 9], na.rm = TRUE), 3), "\n")
cat("max NDVI in region by year (Sep):\n")
print(round(tapply(s$ndvi[s$mon == 9], s$year[s$mon == 9], max, na.rm = TRUE), 3))
# negative correlation SSAH-V: does it come from Aug vs Sep mixing? NDVI by month in SSAH-V vs sd
# Verteilung der NDVI-Werte im Band 18-24 N: Erklärt sie die negative Korrelation in Skript 102?
q <- d[d$Latitude >= 18 & d$Latitude <= 24, ]
cat("SSAH-V NDVI quantiles (all):", round(quantile(q$ndvi, c(.05, .5, .95, .99), na.rm = TRUE), 3), "\n")
