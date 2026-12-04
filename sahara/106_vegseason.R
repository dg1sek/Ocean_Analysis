# 106_vegseason.R -- Q8a-c of PREREG_sahara.md Addition 3: vegetation season from 12 months of NDVI vs rain season (Q7). Run: Rscript 106_vegseason.R
# Implementation details fixed before looking at results: a point-year needs >= 10 of 12 monthly values; curve = calendar year Jan-Dec, values at day 15 of each month, linear interpolation (days 15..350 only).
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript sahara/106_vegseason.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   out/q7_season_box.csv; data/ndvi/sahara-ndvi-{augsep,octnov,decmar,aprjul}-MOD13A3-061-results.csv
# Erzeugt: out/q8_log.txt; out/q8a_trends.csv; out/q8b_corr.csv; out/q8_box_series.csv; out/q8c_peak_month_full.csv
# Vorher auszuführen: 104_season_rain.R
# ------------------------------------------------------------------------------------
# Schutzzeile: Skript 104 (Regenzeit) muss vorher gelaufen sein.
for (f in c("out/q7_season_box.csv")) if (!file.exists(here::here("sahara", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "out/q7_season_box.csv" = "zuerst 104_season_rain.R ausführen"))
set.seed(2026)
# Hilfsfunktionen: Trägheit, Trend mit Intervall (Bonferroni-Niveau 98,3 %), Korrelation mit
# effektiver Stichprobe, Einlesen einer NDVI-Datei (rdf).
ar1 <- function(x) {
  x <- x - mean(x)
  sum(x[-1]*x[-length(x)])/sum(x^2)
}
trend_ci <- function(y, yr, lev = .983) {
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
rdf <- function(f) {
  d <- read.csv(f, check.names = FALSE)
  d$ndvi <- d[["MOD13A3_061__1_km_monthly_NDVI"]]
  d$ndvi[d$ndvi <= -0.2] <- NA
  d$year <- as.integer(substr(d$Date, 1, 4))
  d$mon <- as.integer(substr(d$Date, 6, 7))
  d[, c("ID", "Latitude", "Longitude", "year", "mon", "ndvi")]
}
# Vier NDVI-Dateien, die zusammen alle 12 Monate abdecken: August/September, Oktober/November,
# Dezember-März, April-Juli.
fl <- c("augsep", "octnov", "decmar", "aprjul")
d <- do.call(rbind, lapply(fl, function(k) rdf(sprintf(here::here("sahara", "data", "ndvi", "sahara-ndvi-%s-MOD13A3-061-results.csv"),
    k))))
cat("rows:", nrow(d), " months per point-year check:", unique(table(d$ID, d$year)[1, ]), "\n")
yrs <- 2001:2025
ids <- sort(unique(d$ID))
# Alle Werte in ein Feld Punkt mal Jahr mal Monat legen.
arr <- array(NA_real_, c(length(ids), 25, 12), list(ids, yrs, 1:12))
arr[cbind(match(d$ID, ids), match(d$year, yrs), d$mon)] <- d$ndvi
pl <- unique(d[, c("ID", "Latitude", "Longitude")])
pl <- pl[match(ids, pl$ID), ]
cat("points:", length(ids), " months with a value (share of 300 per point) quantiles:",
    quantile(rowMeans(!is.na(arr[, , ])), c(0, .1, .5, 1)), "\n")
frac <- rowSums(!is.na(arr), dims = 2)
# Nur Punkte mit mindestens 80 % gültigen Werten.
okp <- rowSums(!is.na(arr))/300 >= .8
# Mittlerer Jahresgang des NDVI je Punkt; amp = Unterschied zwischen höchstem und tiefstem Monat.
# Für die Auswertung zählen nur Punkte im Sahel (10-18 N) mit amp von mindestens 0,1, also solche
# mit einer echten Vegetationszeit.
cyc <- apply(arr, c(1, 3), mean, na.rm = TRUE)
amp <- apply(cyc, 1, function(z) max(z) - min(z))
sel <- okp & pl$Latitude >= 10 & pl$Latitude <= 18 & amp >= .1
cat("points 10-18N:", sum(pl$Latitude >= 10 & pl$Latitude <= 18), " valid (>=80 %):",
    sum(okp & pl$Latitude >= 10 & pl$Latitude <= 18), " amplitude >= 0.1:", sum(sel), "\n")
# Vegetationszeit: Aus den zwölf Monatswerten eines Jahres eine glatte Kurve (lineare Interpolation)
# bilden. Beginn = erster Tag, an dem die Kurve eine Schwelle (z.B. 50 % der Spanne zwischen Minimum
# und Maximum) überschreitet, Ende = letzter Tag, an dem sie darunter fällt.
dd <- 15:350
# Hilfsfunktion season(v, p): gibt Beginn und Ende der Vegetationszeit für den Schwellenanteil p
# zurück (NA, wenn nicht bestimmbar).
season <- function(v, p) {
  if (sum(!is.na(v)) < 10) return(c(NA, NA))
  ok <- !is.na(v)
  cu <- approx(c(15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349)[ok], v[ok], xout = dd, rule = 1)$y
  cu <- cu[!is.na(cu)]
  dx <- dd[seq_along(cu)]
  th <- min(cu) + p*(max(cu) - min(cu))
  up <- which(cu[-1] >= th & cu[-length(cu)] < th)
  dn <- which(cu[-1] < th & cu[-length(cu)] >= th)
  if (!length(up) || !length(dn)) return(c(NA, NA))
  g <- up[1]
  s <- dn[length(dn)]
  if (s <= g) return(c(NA, NA))
  c(dx[g], dx[s])
}
# Drei Schwellen (50, 30, 70 %), um zu prüfen, ob das Ergebnis davon abhängt.
S <- list()
for (p in c(.5, .3, .7)) {
  gs <- array(NA_real_, c(sum(sel), 25, 2))
  for (i in seq_len(sum(sel))) for (k in 1:25) gs[i, k, ] <- season(arr[which(sel)[i], k, ], p)
  S[[as.character(p)]] <- gs
}
# Regenzeit aus Skript 104 zum Vergleich.
q7 <- read.csv(here::here("sahara", "out", "q7_season_box.csv"))
q7 <- q7[q7$year %in% yrs, ]
res <- NULL
cor_res <- NULL
box <- list()
# Q8a: Trends der Vegetationszeit (Beginn, Ende, Länge) in Tagen je Jahrzehnt. Q8b: Korrelation
# (ohne Trend) zwischen Vegetationszeit und Regenzeit; die Vorabregel verlangt |r| über 0,4 und p
# unter 0,05.
for (p in names(S)) {
  gs <- S[[p]]
  bx <- function(m) sapply(1:25, function(k) {
    v <- m[, k]
    if (mean(!is.na(v)) < .8) NA else mean(v, na.rm = TRUE)
  })
  B <- data.frame(year = yrs, greenup = bx(gs[, , 1]), senesc = bx(gs[, , 2]),
      found_share = sapply(1:25, function(k) mean(!is.na(gs[, k, 1]))))
  B$length <- B$senesc - B$greenup
  box[[p]] <- B
  for (v in c("greenup", "senesc", "length")) {
    z <- B[[v]]
    ok <- !is.na(z)
    ci <- trend_ci(z[ok], yrs[ok])
    res <- rbind(res, data.frame(threshold = p, measure = v, mean = round(mean(z, na.rm = TRUE), 1),
        slope_days_per_dec = round(10*ci["slope"], 2), lo98.3 = round(10*ci["lo"], 2),
        hi98.3 = round(10*ci["hi"], 2), n_years = sum(ok), excludes0 = ci["lo"] > 0 | ci["hi"] < 0))
  }
  for (pr in list(c("greenup", "onset"), c("senesc", "cessation"), c("length", "length"))) {
    x <- B[[pr[1]]]
    y <- q7[[pr[2]]]
    ok <- !is.na(x) & !is.na(y)
    xr <- resid(lm(x[ok] ~ yrs[ok]))
    yr <- resid(lm(y[ok] ~ yrs[ok]))
    cr <- corr_ne(xr, yr)
    cr0 <- cor(x[ok], y[ok])
    cor_res <- rbind(cor_res, data.frame(threshold = p, veg = pr[1], rain = pr[2],
        r_detrended = round(cr["r"], 2), n_eff = round(cr["n_eff"], 1), p = round(cr["p"], 4),
        r_raw = round(cr0, 2), rule_met = abs(cr["r"]) > .4 & cr["p"] < .05))
  }
}
# Ausgaben auch in q8_log.txt.
sink(here::here("sahara", "out", "q8_log.txt"), split = TRUE)
cat("Q8a: vegetation season, points 10-18N (n =", sum(sel),
    "), 2001-2025, trends per decade (98.3 % Bonferroni interval)\n")
print(res, row.names = FALSE)
cat("\nQ8b: detrended correlation vegetation season vs rain season (Q7, box 10-18N)\n")
print(cor_res, row.names = FALSE)
cat("\nBox series (50 %):\n")
print(round(box[["0.5"]], 1), row.names = FALSE)
cat("\nrain season (Q7) 2001-2025:\n")
print(round(q7[, c("year", "onset", "cessation", "length")], 1), row.names = FALSE)
# Q8c: peak month, all 12 months
# Q8c: In welchem Monat ist der NDVI jedes Punkts am höchsten (alle 12 Monate)? Anteile nach
# Breitenband.
pk <- apply(cyc, 1, function(z) if (all(is.na(z))) NA_integer_ else which.max(z))
band <- cut(pl$Latitude, c(11.9, 14, 16, 18, 24))
ok2 <- okp & !is.na(pk)
cat("\nQ8c: month of highest mean NDVI (12 months), share % of points by latitude band 12-14, 14-16, 16-18, 18-24N (valid points)\n")
tb <- table(band[ok2], factor(pk[ok2], 1:12))
print(round(100*prop.table(tb, 1), 0))
print(table(band[ok2]))
s1218 <- ok2 & pl$Latitude >= 12 & pl$Latitude <= 18
cat("share of points 12-18N peaking in Aug/Sep:", round(100*mean(pk[s1218] %in% 8:9), 1),
    "%, Aug-Oct:", round(100*mean(pk[s1218] %in% 8:10), 1), "%, outside Jul-Nov:",
    round(100*mean(!(pk[s1218] %in% 7:11)), 1), "%\n")
cat("mean seasonal cycle of NDVI, points selected (Jan-Dec):", round(colMeans(cyc[sel, ]), 3), "\n")
sink()
write.csv(res, here::here("sahara", "out", "q8a_trends.csv"), row.names = FALSE)
write.csv(cor_res, here::here("sahara", "out", "q8b_corr.csv"), row.names = FALSE)
write.csv(box[["0.5"]], here::here("sahara", "out", "q8_box_series.csv"), row.names = FALSE)
write.csv(as.data.frame.matrix(tb), here::here("sahara", "out", "q8c_peak_month_full.csv"))
