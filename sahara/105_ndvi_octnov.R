# 105_ndvi_octnov.R -- Oct+Nov NDVI (PREREG Addition 3: Q5 rules re-applied to Oct/Nov, Q8c partial (peak among Aug-Nov), Q8d). Run: Rscript 105_ndvi_octnov.R
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript sahara/105_ndvi_octnov.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   data/chirps_sahara.nc; data/ndvi/sahara-ndvi-augsep-MOD13A3-061-results.csv; data/ndvi/sahara-ndvi-octnov-MOD13A3-061-results.csv; out/q5_series.csv
# Erzeugt: out/q5b_octnov.csv; out/q5b_octnov_series.csv; out/q8c_peak_month_partial.csv
# Vorher auszuführen: 102_vegetation.R
# ------------------------------------------------------------------------------------
# 105: Dieselben Regeln wie in 102, aber für Oktober und November, dazu Q8c (in welchem Monat liegt
# der NDVI-Gipfel) und Q8d (Block von 2024). Schutzzeile: 102 muss vorher gelaufen sein.
for (f in c("out/q5_series.csv")) if (!file.exists(here::here("sahara", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "out/q5_series.csv" = "zuerst 102_vegetation.R ausführen"))
suppressMessages(library(ncdf4))
set.seed(2026)
# Hilfsfunktionen wie in 102: Trägheit, Trend mit Intervall, Korrelation mit effektiver Stichprobe.
ar1 <- function(x) {
  x <- x - mean(x)
  sum(x[-1]*x[-length(x)])/sum(x^2)
}
trend_ci <- function(y, yr, lev = .95) {
  f <- lm(y ~ yr)
  r <- resid(f)
  phi <- max(0, ar1(r))
  n <- length(y)
  ne <- max(3, n*(1 - phi)/(1 + phi))
  b <- coef(summary(f))[2, 1:2]
  tq <- qt(1 - (1 - lev)/2, ne - 2)
  c(slope = b[[1]], lo = b[[1]] - tq*b[[2]]*sqrt(n/ne), hi = b[[1]] + tq*b[[2]]*sqrt(n/ne),
      phi = phi, n_eff = ne)
}
corr_ne <- function(x, y) {
  r <- cor(x, y)
  n <- length(x)
  a <- max(0, ar1(x))*max(0, ar1(y))
  ne <- max(3, n*(1 - a)/(1 + a))
  tt <- r*sqrt((ne - 2)/(1 - r^2))
  c(r = r, n_eff = ne, p = 2*pt(-abs(tt), ne - 2))
}
# Eine NDVI-Datei lesen, Füllwerte (unter -0,2) entfernen, Jahr und Monat bestimmen.
rdf <- function(f) {
  d <- read.csv(f, check.names = FALSE)
  d$ndvi <- d[["MOD13A3_061__1_km_monthly_NDVI"]]
  d$ndvi[d$ndvi <= -0.2] <- NA
  d$year <- as.integer(substr(d$Date, 1, 4))
  d$mon <- as.integer(substr(d$Date, 6, 7))
  d[, c("ID", "Latitude", "Longitude", "year", "mon", "ndvi")]
}
# August/September- und Oktober/November-Dateien zusammenführen.
d <- rbind(rdf(here::here("sahara", "data", "ndvi", "sahara-ndvi-augsep-MOD13A3-061-results.csv")),
    rdf(here::here("sahara", "data", "ndvi", "sahara-ndvi-octnov-MOD13A3-061-results.csv")))
yrs <- 2001:2025
cat("rows Oct/Nov:", sum(d$mon %in% 10:11), " missing/fill:", sum(is.na(d$ndvi[d$mon %in% 10:11])), "\n")
# Nur Oktober und November; Punkte mit mindestens 80 % gültigen Werten behalten.
on <- d[d$mon %in% 10:11, ]
ok <- tapply(!is.na(on$ndvi), on$ID, function(v) sum(v)/50)
valid <- names(ok)[ok >= 0.8]
cat("valid points Oct/Nov (>=80 % of 50):", length(valid), "of", length(ok), "\n")
on <- on[on$ID %in% valid, ]
idx <- tapply(on$ndvi, list(on$ID, on$year), mean, na.rm = TRUE)
idx[is.nan(idx)] <- NA
lat <- setNames(unique(on[, c("ID", "Latitude")])$Latitude,
    unique(on[, c("ID", "Latitude")])$ID)[rownames(idx)]
# CHIRPS JJAS box rain (monthly)
# CHIRPS-Sommerregen der Bänder für den Vergleich.
nc <- nc_open(here::here("sahara", "data", "chirps_sahara.nc"))
P <- ncvar_get(nc, "precip")
lon <- nc$dim$longitude$vals
la <- nc$dim$latitude$vals
tm <- as.POSIXct(nc$dim$time$vals, origin = "1970-01-01", tz = "UTC")
nc_close(nc)
P[P < 0] <- NA
ry <- as.integer(format(tm, "%Y"))
rm <- as.integer(format(tm, "%m"))
rain <- function(lo, hi) {
  li <- which(lon >= -16 & lon <= 40)
  l2 <- which(la >= lo & la <= hi)
  w <- cos(la[l2]*pi/180)
  mm <- apply(P[li, l2, , drop = FALSE], 3,
      function(m) weighted.mean(m, matrix(rep(w, each = length(li)), length(li)), na.rm = TRUE))
  sapply(2001:2024, function(y) sum(mm[ry == y & rm %in% 6:9]))
}
# Die August/September-Reihen aus 102 zum Vergleich.
as_ <- read.csv(here::here("sahara", "out", "q5_series.csv"))
res <- NULL
ser <- data.frame(year = yrs)
# Je Band: NDVI-Reihe Oktober/November, Trend mit Intervall, Korrelation mit Regen und mit der
# August/September-Reihe.
for (b in list(c("SAHEL-V", 12, 18), c("SSAH-V", 18, 24))) {
  s <- as.numeric(b[2:3])
  sel <- lat >= s[1] & lat <= s[2]
  m <- idx[sel, , drop = FALSE]
  v <- colMeans(m, na.rm = TRUE)
  ser[[b[1]]] <- v
  ci <- trend_ci(v, yrs)
  r <- rain(s[1], s[2])
  rd <- corr_ne(resid(lm(v[1:24] ~ yrs[1:24])), resid(lm(r ~ yrs[1:24])))
  va <- as_[[gsub("-", ".", b[1])]]
  rda <- corr_ne(resid(lm(v ~ yrs)), resid(lm(va ~ yrs)))
  res <- rbind(res, data.frame(box = b[1], n_points = sum(sel),
      mean_ndvi_OctNov = round(mean(v), 3), mean_ndvi_AugSep = round(mean(va), 3),
      first5 = round(mean(v[1:5]), 3), last5 = round(mean(v[21:25]), 3),
      slope_per_dec = round(10*ci["slope"], 4), lo = round(10*ci["lo"], 4),
      hi = round(10*ci["hi"], 4), greening_supported = unname(ci["lo"] > 0),
      r_rain_detr = round(rd["r"], 2), p_rain = round(rd["p"], 4),
      r_with_AugSep_detr = round(rda["r"], 2)))
}
cat("\nOct/Nov NDVI index, same rules as Q5:\n")
print(t(res))
write.csv(res, here::here("sahara", "out", "q5b_octnov.csv"), row.names = FALSE)
write.csv(ser, here::here("sahara", "out", "q5b_octnov_series.csv"), row.names = FALSE)
# Q8c partial: peak month among Aug, Sep, Oct, Nov per point (mean over years), by latitude band
# Q8c (teilweise): In welchem der Monate August bis November ist der NDVI jedes Punkts am höchsten?
# Anteile nach Breitenband.
a4 <- d[d$ID %in% valid, ]
mm <- tapply(a4$ndvi, list(a4$ID, a4$mon), mean, na.rm = TRUE)
pk <- c(8, 9, 10, 11)[apply(mm[, c("8", "9", "10", "11")], 1, which.max)]
la2 <- setNames(unique(a4[, c("ID", "Latitude")])$Latitude,
    unique(a4[, c("ID", "Latitude")])$ID)[rownames(mm)]
amp <- apply(mm[, c("8", "9", "10", "11")], 1, function(z) max(z) - min(z))
band <- cut(la2, c(11.9, 14, 16, 18, 24))
cat("\nQ8c (partial): month of the highest of Aug/Sep/Oct/Nov mean NDVI, share of points by latitude band (12-14, 14-16, 16-18, 18-24N):\n")
tb <- table(band, pk)
print(round(100*prop.table(tb, 1), 0))
write.csv(as.data.frame.matrix(tb), here::here("sahara", "out", "q8c_peak_month_partial.csv"))
cat("share of points 12-18N whose Aug-Nov peak is Oct or Nov:",
    round(100*mean(pk[la2 >= 12 & la2 <= 18] >= 10), 1), "% ; mean NDVI Aug/Sep/Oct/Nov of 12-18N:",
    round(colMeans(mm[la2 >= 12 & la2 <= 18, c("8", "9", "10", "11")], na.rm = TRUE), 3), "\n")
# Q8d: block region (grid only reaches 24N, so 22-24N here), Oct-Nov 2024 vs 2001-2023
# Q8d: Punkte im Blockgebiet (22-24 N, 12-5 W; das Gitter reicht nur bis 24 N). z-Wert = wie viele
# Standardabweichungen liegt Oktober/November 2024 über dem Mittel 2001-2023?
reg <- rownames(idx)[lat >= 22 & lat <= 24 & setNames(unique(on[, c("ID", "Longitude")])$Longitude,
    unique(on[, c("ID", "Longitude")])$ID)[rownames(idx)] >= -12 & setNames(unique(on[,
        c("ID", "Longitude")])$Longitude,
        unique(on[, c("ID", "Longitude")])$ID)[rownames(idx)] <= -5]
z <- sapply(reg, function(i) {
  v <- idx[i, ]
  (v["2024"] - mean(v[as.character(2001:2023)], na.rm = TRUE))/sd(v[as.character(2001:2023)], na.rm = TRUE)
})
cat("\nQ8d: points 22-24N, 12W-5W:", length(reg), " z-score Oct/Nov 2024 vs 2001-23: median",
    round(median(z, na.rm = TRUE), 2), " share z>2:", round(100*mean(z > 2, na.rm = TRUE), 1),
    "%  max z", round(max(z, na.rm = TRUE), 2), "; mean NDVI 2024 vs mean 2001-23:",
    round(mean(idx[reg, "2024"], na.rm = TRUE), 3),
    round(mean(idx[reg, as.character(2001:2023)], na.rm = TRUE), 3), "\n")
cat("region mean NDVI Oct/Nov by year:\n")
print(round(colMeans(idx[reg, , drop = FALSE], na.rm = TRUE), 3))
cat("all 1-degree points 22-24N (any longitude), z 2024: share z>2:",
    round(100*mean(sapply(rownames(idx)[lat >= 22 & lat <= 24], function(i) {
      v <- idx[i, ]
      (v["2024"] - mean(v[as.character(2001:2023)], na.rm = TRUE))/sd(v[as.character(2001:2023)],
          na.rm = TRUE)
    }) > 2,
        na.rm = TRUE), 1),
    "% (comparison)\n")
