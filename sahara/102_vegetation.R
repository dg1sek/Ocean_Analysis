# 102_vegetation.R -- Q5 of PREREG_sahara.md (MODIS NDVI Aug+Sep, 741 points, 2001-2025). Run: Rscript 102_vegetation.R
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript sahara/102_vegetation.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   data/chirps_sahara.nc; data/ndvi/sahara-ndvi-augsep-MOD13A3-061-results.csv
# Erzeugt: out/q5_vegetation.csv; out/q5_series.csv; out/ndvi_fig.png
# Vorher auszuführen: nichts (läuft allein), muss aber VOR 105 laufen
# ------------------------------------------------------------------------------------
# Schutzzeile: Die NDVI-Datei (Vegetationsindex, MODIS, NASA AppEEARS) muss in sahara/data/ndvi
# liegen. Diese Daten sind nicht öffentlich im Fork, nur im privaten Repository.
for (f in c("data/ndvi/sahara-ndvi-augsep-MOD13A3-061-results.csv")) if (!file.exists(here::here("sahara", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "data/ndvi/sahara-ndvi-augsep-MOD13A3-061-results.csv" = "NDVI-Datei aus dem privaten Repo (daten/) nach data/ndvi/ kopieren"))
suppressMessages({
  library(ncdf4)
})
set.seed(2026)
# Hilfsfunktionen: Trägheit (ar1), Trend mit Intervall (trend_ci) und Korrelation mit effektiver
# Stichprobe (corr_ne), wie in 100.
ar1 <- function(x) {
  x <- x - mean(x)
  sum(x[-1]*x[-length(x)])/sum(x^2)
}
trend_ci <- function(y, yr) {
  f <- lm(y ~ yr)
  r <- resid(f)
  phi <- max(0, ar1(r))
  n <- length(y)
  ne <- max(3, n*(1 - phi)/(1 + phi))
  b <- coef(summary(f))[2, 1:2]
  tq <- qt(.975, ne - 2)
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
# Q5: Wird die Sahara grüner? NDVI (Vegetationsindex) August und September, 741 Punkte, 2001-2025.
d <- read.csv(here::here("sahara", "data", "ndvi", "sahara-ndvi-augsep-MOD13A3-061-results.csv"), check.names = FALSE)
nm <- grep("_1_km_monthly_NDVI$", names(d), value = TRUE)
d$ndvi <- d[[nm]]
cat("rows", nrow(d), " points", length(unique(d$ID)), " NDVI range", range(d$ndvi, na.rm = TRUE),
    " NA", sum(is.na(d$ndvi)), " fill(<= -0.2)", sum(d$ndvi <= -0.2, na.rm = TRUE), "\n")
# Ungültige Werte (fehlend oder unter -0,2) entfernen.
d$ndvi[is.na(d$ndvi) | d$ndvi <= -0.2] <- NA
d$year <- as.integer(substr(d$Date, 1, 4))
d$mon <- as.integer(substr(d$Date, 6, 7))
pts <- unique(d[, c("ID", "Latitude", "Longitude")])
yrs <- 2001:2025
# Nur Punkte mit mindestens 80 % gültigen Werten.
ok <- tapply(!is.na(d$ndvi), d$ID, mean)
valid <- names(ok)[ok >= 0.8]
cat("valid points (>=80% of 50 values):", length(valid), "of", length(ok), "\n")
d <- d[d$ID %in% valid, ]
# Tabelle Punkt mal Jahr (Jahresmittel von August und September).
idx <- tapply(d$ndvi, list(d$ID, d$year), mean, na.rm = TRUE)   # point x year
idx[is.nan(idx)] <- NA
lat <- setNames(pts$Latitude, pts$ID)[rownames(idx)]
# Zwei Breitenbänder: Sahel (12-18 N) und südliche Sahara (18-24 N).
boxes <- list("SAHEL-V" = c(12, 18), "SSAH-V" = c(18, 24))
# CHIRPS JJAS rain of the same boxes
# Regen Juni-September derselben Bänder aus CHIRPS, für den Vergleich mit dem NDVI.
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
res <- NULL
series <- data.frame(year = yrs)
# Je Band: Mittel und Median des NDVI, Trend mit 95-%-Intervall, Anteil der Punkte mit steigendem
# Trend, Korrelation mit dem Regen (roh und ohne Trend). Ergrünung "supported", wenn die Untergrenze
# des Intervalls über 0 liegt.
for (b in names(boxes)) {
  s <- boxes[[b]]
  sel <- lat >= s[1] & lat <= s[2]
  sel[is.na(sel)] <- FALSE
  m <- idx[sel, , drop = FALSE]
  v <- colMeans(m, na.rm = TRUE)
  vmed <- apply(m, 2, median, na.rm = TRUE)
  series[[b]] <- v
  series[[paste0(b, "_median")]] <- vmed
  ci <- trend_ci(v, yrs)
  cm <- trend_ci(vmed, yrs)
  sl <- apply(m, 1, function(y) {
    k <- !is.na(y)
    if (sum(k) < 10) return(c(NA, NA, NA))
    f <- lm(y[k] ~ yrs[k])
    cs <- coef(summary(f))
    c(cs[2, 1], cs[2, 1] - qt(.975, f$df.residual)*cs[2, 2], cs[2, 1] + qt(.975, f$df.residual)*cs[2, 2])
  })
  r <- rain(s[1], s[2])
  series[[paste0(b, "_rainJJAS")]] <- c(r, NA)
  rd <- corr_ne(resid(lm(v[1:24] ~ yrs[1:24])), resid(lm(r ~ yrs[1:24])))
  rr <- corr_ne(v[1:24], r)
  res <- rbind(res, data.frame(box = b, n_points = sum(sel), mean_ndvi = round(mean(v), 3),
      first5 = round(mean(v[1:5]), 3), last5 = round(mean(v[21:25]), 3),
      slope_per_dec = round(10*ci["slope"], 4), lo = round(10*ci["lo"], 4),
      hi = round(10*ci["hi"], 4), phi = round(ci["phi"], 2), n_eff = round(ci["n_eff"], 1),
      greening_supported = unname(ci["lo"] > 0),
      median_slope_per_dec = round(10*cm["slope"], 4), median_lo = round(10*cm["lo"], 4),
      pct_points_pos_slope = round(100*mean(sl[1, ] > 0, na.rm = TRUE), 1),
      pct_points_sig_pos = round(100*mean(sl[2, ] > 0, na.rm = TRUE), 1),
      pct_points_sig_neg = round(100*mean(sl[3, ] < 0, na.rm = TRUE), 1),
      r_raw = round(rr["r"], 2), r_detr = round(rd["r"], 2), n_eff_r = round(rd["n_eff"], 1),
      p_detr = round(rd["p"], 4),
      pct_points_ever_gt_0.2 = round(100*mean(apply(m, 1, max, na.rm = TRUE) > 0.2), 1),
      pct_points_mean_gt_0.2 = round(100*mean(rowMeans(m, na.rm = TRUE) > 0.2), 1)))
}
print(t(res))
write.csv(res, here::here("sahara", "out", "q5_vegetation.csv"), row.names = FALSE)
write.csv(series, here::here("sahara", "out", "q5_series.csv"), row.names = FALSE)
cat("\nBox series (mean Aug/Sep NDVI):\n")
print(round(series[, c("year", "SAHEL-V", "SSAH-V")], 3))
# Abbildung: NDVI (schwarz) gegen Regen (blau).
png(here::here("sahara", "out", "ndvi_fig.png"), 1800, 1000, res = 200)
par(mar = c(3, 4, 2, 4))
plot(yrs, series[["SAHEL-V"]], type = "b", pch = 16, ylab = "mean NDVI Aug/Sep", xlab = "",
    main = "MODIS NDVI Aug+Sep 2001-2025, 12-18N (black) vs rain JJAS (blue)")
abline(lm(series[["SAHEL-V"]] ~ yrs), lty = 2)
par(new = TRUE)
plot(2001:2024, series[["SAHEL-V_rainJJAS"]][1:24], type = "l", col = 4, axes = FALSE, xlab = "", ylab = "")
axis(4, col.axis = 4)
mtext("CHIRPS JJAS rain (mm)", 4, 2.5, col = 4)
dev.off()
