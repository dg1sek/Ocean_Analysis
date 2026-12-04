# funktionen_daten.R -- Einlesen der Zeitreihen. Nur Funktionen, nichts wird beim Laden ausgefuehrt.
# Ersetzt in Alfs Medi_anomaly.R: import_global.ocean() / region_ts() (dort: Raster-Stapel) durch das fertige Regionalmittel.
# Liest die Monatsreihe einer Region aus der CSV-Datei (Zeit als Dezimaljahr).
lese_regionalreihe <- function(datei, region = "MED") {
  # datei: CSV mit Spalten year, month und einer Spalte je Region (z. B. MED)
  roh <- read.csv(datei)
  tibble::tibble(zeit_jahr = roh$year + (roh$month - 1) / 12,   # Dezimaljahr, Monatsanfang
      wert_roh  = roh[[region]])
}
# Jahresgang entfernen wie bei Alf (itsmr::Resid, saisonale Anteile mit 12 und 6 Monaten).
entferne_jahresgang <- function(wert_roh) {
  # wie bei Alf: itsmr::Resid mit saisonaler Komponente 12 Monate und 6 Monate
  itsmr::Resid(wert_roh, c("season", 12, "season", 6))
}
