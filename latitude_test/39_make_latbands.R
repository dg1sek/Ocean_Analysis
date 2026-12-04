# Build monthly ocean-only latitude-band means from ERSSTv6 (needs the ERSST file; see ../regional_test/00_download_ersst.R). Writes data/latband_monthly_ersst.csv
# ---- Reihenfolge und Dateien (Stand 2026-12-04) ----------------------------------------
# Start: Rscript latitude_test/39_make_latbands.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt),
#        oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here
#        (oder .Rproj); das Paket 'here' muss installiert sein.
# Liest:   R/read_nc.R;
#          data/ersst.v6.sst.mnmean.nc (nicht im Repo; Download: Rscript regional_test/00_download_ersst.R)
# Erzeugt: data/latband_monthly_ersst.csv
# Vorher auszuführen: keine (Ergebnisdatei liegt schon im Repo; nur zum Neuerzeugen)
# ------------------------------------------------------------------------------------
# terra liest die ERSST-Datei (Hilfsfunktion fe: erster existierender Pfad).
suppressMessages(library(terra))
fe <- function(...) {
  p <- c(...)
  p[file.exists(p)][1]
}
source(here::here("latitude_test", "R", "read_nc.R"))
E <- fe(here::here("latitude_test", "data", "ersst.v6.sst.mnmean.nc"),
    here::here("regional", "data", "ersst.v6.sst.mnmean.nc"),
    here::here("followup", "data", "ersst.v6.sst.mnmean.nc"),
        here::here("thermostat", "data", "ersst.v6.sst.mnmean.nc"),
    here::here("regional_test", "data", "ersst.v6.sst.mnmean.nc"))
# Schutzzeile: ohne ERSST-Datei Abbruch mit Hinweis zum Download.
if (is.na(E)) stop("ERSSTv6-Datei fehlt -- zuerst Rscript regional_test/00_download_ersst.R ausführen")
stopifnot(!is.na(E))
r <- tryCatch(rast(E, subds = "sst"),
    error = function(e) tryCatch(rast(E), error = function(e2) rast_nc(E, "sst")))
n <- nlyr(r)
tm <- seq(as.Date("1850-01-01"), by = "month", length.out = n)
yr <- as.integer(format(tm, "%Y"))
mo <- as.integer(format(tm, "%m"))
S <- values(r)
S[S < -5 | S > 45] <- NA
lat <- xyFromCell(r, 1:ncell(r))[, 2]
# Abweichungen vom Mittel 1991-2020 je Zelle und Kalendermonat.
inb <- yr >= 1991 & yr <= 2020
A <- S
for (m in 1:12) A[, mo == m] <- S[, mo == m] - rowMeans(S[, inb & mo == m], na.rm = TRUE)
# Sechs Breitenbänder von 60 S bis 60 N (je 20 Grad).
bands <- list("60-40S" = c(-60, -40), "40-20S" = c(-40, -20), "20S-0" = c(-20, 0),
    "0-20N" = c(0, 20), "20-40N" = c(20, 40), "40-60N" = c(40, 60))
out <- data.frame(year = yr, month = mo)
# Je Band das mit cos(Breite) gewichtete Mittel über alle Zellen mit Daten (nur Ozean) für jeden
# Monat.
for (b in names(bands)) {
  k <- which(lat >= bands[[b]][1] & lat < bands[[b]][2])
  w <- cos(lat[k] * pi / 180)
  X <- A[k, , drop = FALSE]
  out[[b]] <- colSums(X * w, na.rm = TRUE) / colSums((!is.na(X)) * w)
  cat(b, ": cells", length(k), ", ocean cells with data in Jan 2000:",
      sum(!is.na(X[, which(yr == 2000 & mo == 1)])), "\n")
}
# Ergebnis in latitude_test/data/latband_monthly_ersst.csv. Diese Datei ist im Repo; das Skript ist
# nur nötig, wenn man sie neu bauen will.
dir.create(here::here("latitude_test", "data"), showWarnings = FALSE)
write.csv(out, here::here("latitude_test", "data", "latband_monthly_ersst.csv"), row.names = FALSE)
cat("written\n")
