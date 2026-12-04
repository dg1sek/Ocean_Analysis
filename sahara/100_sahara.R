# 100_sahara.R -- see PREREG_sahara.md. Run: Rscript 100_sahara.R   (data: data/chirps_sahara.nc, GPCC path below)
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript sahara/100_sahara.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   data/chirps_sahara.nc; ../harmonic_test/data/regional_monthly_ersst.csv; GPCC-Datei (Umgebungsvariable GPCC_FILE, Standard data/gpcc_v2020_1x1.nc)
# Erzeugt: out/q1_trend.csv; out/q2_sep2024.csv; out/q3_link.csv; out/q4a_gpcc_link.csv; out/sahara_fig.png
# Vorher auszuführen: nichts (läuft allein)
# ------------------------------------------------------------------------------------
# Schutzzeile: Die Regendatei CHIRPS (Satelliten-Niederschlag) muss in sahara/data liegen (Download
# siehe README).
for (f in c("data/chirps_sahara.nc")) if (!file.exists(here::here("sahara", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "data/chirps_sahara.nc" = "Datei aus dem privaten Repo (daten/chirps_sahara.nc) kopieren"))
# ncdf4 liest die netCDF-Dateien, terra wird für die Zusammenhangs-Analyse von Gitterzellen
# gebraucht.
suppressMessages({
  library(ncdf4)
  library(terra)
})
set.seed(2026)
# Pfad der GPCC-Regendatei (Niederschlag seit 1901, 1 Grad). Kann über die Umgebungsvariable
# GPCC_FILE geändert werden.
GP <- Sys.getenv("GPCC_FILE", here::here("sahara", "data", "gpcc_v2020_1x1.nc"))   # GPCC v2020 1 deg, see README
# Meerestemperaturen der Regionen aus regional_test. jj_sst = Mittel Juni bis September (Regenzeit
# der Sahelzone).
sst <- read.csv(here::here("harmonic_test", "data", "regional_monthly_ersst.csv"))
jj_sst <- function(col, yrs) sapply(yrs, function(y) mean(sst[[col]][sst$year == y & sst$month %in% 6:9]))
# Trägheit (Autokorrelation) einer Reihe: nahe 0 = Zufall, nahe 1 = Wert hängt stark vom Vorjahr ab.
ar1 <- function(x) {
  x <- x - mean(x)
  sum(x[-1]*x[-length(x)])/sum(x^2)
}
# Trend mit 95-%-Intervall. Wegen der Trägheit wird die effektive Zahl unabhängiger Jahre ne
# verkleinert; sonst wäre das Intervall zu schmal.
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
# Korrelation mit p-Wert, ebenfalls mit effektiver Zahl unabhängiger Jahre ne.
corr_ne <- function(x, y) {
  r <- cor(x, y)
  n <- length(x)
  a <- max(0, ar1(x))*max(0, ar1(y))
  ne <- max(3, n*(1 - a)/(1 + a))
  tt <- r*sqrt((ne - 2)/(1 - r^2))
  c(r = r, n_eff = ne, p = 2*pt(-abs(tt), ne - 2))
}
# ---------- CHIRPS
# CHIRPS: Monatsregen 1981-2024 laden, negative Werte (= fehlt) entfernen, Jahr und Monat bestimmen.
nc <- nc_open(here::here("sahara", "data", "chirps_sahara.nc"))
dn <- sapply(nc$var$precip$dim, function(d) d$name)
cat("CHIRPS dims:", dn, "\n")
P <- ncvar_get(nc, "precip")
lon <- nc$dim$longitude$vals
lat <- nc$dim$latitude$vals
tm <- as.POSIXct(nc$dim$time$vals, origin = "1970-01-01", tz = "UTC")
nc_close(nc)
P[P < 0] <- NA
yr <- as.integer(format(tm, "%Y"))
mo <- as.integer(format(tm, "%m"))
cat("CHIRPS:", range(tm), " dim", dim(P), "\n")
# Flächengewichtetes Mittel (cos(Breite)) des Regens in einem Rechteck für jeden Monat.
boxmean <- function(P, lo, la, ix) {
  li <- which(lon >= lo[1] & lon <= lo[2])
  la_i <- which(lat >= la[1] & lat <= la[2])
  w <- cos(lat[la_i]*pi/180)
  apply(P[li, la_i, ix, drop = FALSE], 3, function(m) {
    ww <- matrix(rep(w, each = length(li)), length(li))
    weighted.mean(m, ww, na.rm = TRUE)
  })
}
yrs <- 1981:2024
# Drei Bänder: Sahel (10-18 N), südliche Sahara (18-25 N), Kern der Sahara (25-32 N). J = Regen
# Juni-September je Jahr.
boxes <- list(SAHEL = c(10, 18), SSAH = c(18, 25), CORE = c(25, 32))
J <- list()
for (b in names(boxes)) {
  mm <- boxmean(P, c(-17, 40), boxes[[b]], seq_along(yr))
  J[[b]] <- sapply(yrs, function(y) sum(mm[yr == y & mo %in% 6:9]))
}
# Q1: Trend des Sommerregens 1981-2024 je Band (mm je Jahrzehnt und Prozent), mit 95-%-Intervall.
# "supported" = Intervall liegt ganz über 0.
cat("\n=== Q1 JJAS rain trend 1981-2024 (CHIRPS) ===\n")
q1 <- NULL
for (b in names(J)) {
  y <- J[[b]]
  m0 <- mean(y[yrs <= 2010])
  ci <- trend_ci(y, yrs)
  q1 <- rbind(q1, data.frame(box = b, mean_1981_2010_mm = round(m0, 1),
      slope_mm_per_dec = round(10*ci["slope"], 2), lo = round(10*ci["lo"], 2),
      hi = round(10*ci["hi"], 2), pct_per_dec = round(1000*ci["slope"]/m0, 1),
      pct_lo = round(1000*ci["lo"]/m0, 1), pct_hi = round(1000*ci["hi"]/m0, 1),
      phi = round(ci["phi"], 2), n_eff = round(ci["n_eff"], 1),
      mean_1981_99 = round(mean(y[yrs <= 1999]), 1),
      mean_2000_24 = round(mean(y[yrs >= 2000]), 1), supported = ci["lo"] > 0))
}
print(q1, row.names = FALSE)
write.csv(q1, here::here("sahara", "out", "q1_trend.csv"), row.names = FALSE)
# Q2: Der September 2024 war außergewöhnlich nass. In wie vielen Zellen lag der Regen eines einzigen
# Monats über der mittleren JAHRESsumme, und wie groß ist der größte zusammenhängende Block?
cat("\n=== Q2 Sep 2024 against the cell's mean annual total ===\n")
ann <- sapply(1981:2023, function(y) {
  i <- which(yr == y)
  apply(P[, , i, drop = FALSE], c(1, 2), sum)
}, simplify = "array")
annm <- apply(ann, c(1, 2), mean, na.rm = TRUE)
sep24 <- P[, , which(yr == 2024 & mo == 9)]
cat("check: Sep-2024 months found:", sum(yr == 2024 & mo == 9), "\n")
# Hilfsfunktion: zählt solche Zellen in einem Rechteck und findet den größten zusammenhängenden
# Fleck (8-Nachbarschaft).
q2f <- function(lo, la, lab) {
  li <- which(lon >= lo[1] & lon <= lo[2])
  lai <- which(lat >= la[1] & lat <= la[2])
  ex <- sep24[li, lai] > annm[li, lai] & annm[li, lai] > 0
  ex[is.na(ex)] <- FALSE
  r <- rast(t(ex[, ncol(ex):1]*1),
      extent = ext(min(lon[li]) - .125, max(lon[li]) + .125, min(lat[lai]) - .125, max(lat[lai]) + .125))
  pt <- patches(classify(r, cbind(0, NA)), directions = 8, zeroAsNA = TRUE)
  big <- if (all(is.na(values(pt)))) 0 else max(table(values(pt)))
  if (big > 0) {
    tb <- table(values(pt))
    id <- as.integer(names(tb)[which.max(tb)])
    cc <- xyFromCell(pt, which(values(pt) == id))
    cat(sprintf("   largest block centred at %.1fN %.1fE, lat %.1f-%.1f, lon %.1f-%.1f\n",
        mean(cc[, 2]), mean(cc[, 1]), min(cc[, 2]), max(cc[, 2]), min(cc[, 1]), max(cc[, 1])))
  }
  cat(sprintf("%s: %.2f%% of %d cells had Sep-2024 rain above their mean ANNUAL total; largest connected block %d cells (%d km2 approx); max ratio Sep24/annual %.1f; max Sep24 %.0f mm\n",
      lab, 100*mean(ex), length(ex), big, round(big*27.8^2),
      max(sep24[li, lai]/pmax(annm[li, lai], 1), na.rm = TRUE), max(sep24[li, lai], na.rm = TRUE)))
  data.frame(box = lab, pct_cells = 100*mean(ex), largest_block_cells = big)
}
q2 <- rbind(q2f(c(-9, 8), c(27, 32), "Morocco/Algeria strip 27-32N 9W-8E"),
    q2f(c(-17, 40), c(18, 32), "Sahara strip 18-32N"))
write.csv(q2, here::here("sahara", "out", "q2_sep2024.csv"), row.names = FALSE)
# ---------- Q3
# Q3: Zusammenhang Sahel-Regen und Meerestemperatur (Nordatlantik, Mittelmeer): roh, ohne Trend und
# als Jahresdifferenzen.
cat("\n=== Q3 link JJAS rain (CHIRPS) with JJAS SST 1981-2024 ===\n")
S <- sapply(c("NATL_SUBTROP", "NATL_SUBPOLAR", "MED"), jj_sst, yrs = yrs)
q3 <- NULL
for (b in c("SAHEL", "SSAH")) for (s in colnames(S)) {
  x <- J[[b]]
  y <- S[, s]
  a <- corr_ne(x, y)
  d <- corr_ne(resid(lm(x ~ yrs)), resid(lm(y ~ yrs)))
  fd <- corr_ne(diff(x), diff(y))
  q3 <- rbind(q3, data.frame(rain = b, sst = s, r_raw = round(a["r"], 2),
      r_detrended = round(d["r"], 2), n_eff = round(d["n_eff"], 1), p_detr = signif(d["p"], 2),
      r_first_diff = round(fd["r"], 2), p_fd = signif(fd["p"], 2)))
}
print(q3, row.names = FALSE)
write.csv(q3, here::here("sahara", "out", "q3_link.csv"), row.names = FALSE)
# ---------- Q4 GPCC
# Q4: Dasselbe mit dem langen GPCC-Datensatz 1901-2019 im Band 10-20 N. Die Datei wird in zwei
# Teilen gelesen (Länge 17 W-0 und 0-40 E) und zusammengesetzt.
cat("\n=== Q4 GPCC 1901-2019, JJAS, box 10-20N 17W-40E ===\n")
g <- nc_open(GP)
gl <- g$dim$lon$vals
ga <- g$dim$lat$vals
gt <- as.Date(g$dim$time$vals, origin = "1800-01-01")
la_i <- which(ga >= 10 & ga <= 20)
G1 <- ncvar_get(g, "precip", start = c(1, min(la_i), 1), count = c(41, length(la_i), -1))
G2 <- ncvar_get(g, "precip", start = c(344, min(la_i), 1), count = c(17, length(la_i), -1))
nc_close(g)
GGa <- array(NA_real_, c(58, dim(G1)[2], dim(G1)[3]))
GGa[1:17, , ] <- G2
GGa[18:58, , ] <- G1
w <- cos(ga[la_i]*pi/180)
mmg <- apply(GGa, 3, function(m) {
  m[m < 0 | m > 5000] <- NA
  ww <- matrix(rep(w, each = nrow(m)), nrow(m))
  weighted.mean(m, ww, na.rm = TRUE)
})
gy <- as.integer(format(gt, "%Y"))
gm <- as.integer(format(gt, "%m"))
yg <- 1901:2019
JG <- sapply(yg, function(y) sum(mmg[gy == y & gm %in% 6:9]))
cat("Sahel JJAS GPCC: mean", round(mean(JG)), "mm; 1950-1969 mean",
    round(mean(JG[yg %in% 1950:1969])), "; 1982-1999", round(mean(JG[yg %in% 1982:1999])),
    "; 2000-2019", round(mean(JG[yg %in% 2000:2019])), "\n")
Sg <- sapply(c("NATL_SUBTROP", "NATL_SUBPOLAR", "MED"), jj_sst, yrs = yg)
q4 <- NULL
for (s in colnames(Sg)) {
  d <- corr_ne(resid(lm(JG ~ yg)), resid(lm(Sg[, s] ~ yg)))
  q4 <- rbind(q4, data.frame(sst = s, r_detrended = round(d["r"], 2), n_eff = round(d["n_eff"], 1),
      p = signif(d["p"], 2)))
}
print(q4, row.names = FALSE)
write.csv(q4, here::here("sahara", "out", "q4a_gpcc_link.csv"), row.names = FALSE)
# Q4b: Periodogramm. Gibt es im Sahel-Regen einen Gipfel bei 60-100 Jahren über dem Rauschen? p aus
# 1000 AR(1)-Zufallsreihen.
pgm <- function(x) {
  x <- x - mean(x)
  n <- length(x)
  f <- Mod(fft(c(x, rep(0, 7*n))))^2
  fr <- (0:(length(f) - 1))/length(f)
  per <- 1/fr[-1]
  ok <- per >= 60 & per <= 100
  c(max(f[-1][ok]), per[ok][which.max(f[-1][ok])])
}
ob <- pgm(JG)
ph <- ar1(JG)
sdi <- sd(JG)*sqrt(1 - ph^2)
sim <- replicate(1000, {
  e <- as.numeric(stats::filter(rnorm(length(JG) + 100, 0, sdi), ph,
      method = "recursive"))[-(1:100)]
  pgm(e)[1]
})
cat(sprintf("Q4b Sahel JJAS 1901-2019: strongest periodogram value in 60-100 yr at %.0f yr; AR(1) phi %.2f; p = %.3f (1000 surrogates)\n",
    ob[2], ph, mean(sim >= ob[1])))
# Q4c: 20-Jahre-Mittel von Regen und Meerestemperatur: Korrelation. Wegen der starken Glättung gibt
# es nur etwa 6 unabhängige Blöcke, der Wert ist daher schwach belegt.
run <- function(x, k = 20) stats::filter(x, rep(1/k, k), sides = 2)
ra <- run(JG)
rb <- run(Sg[, "NATL_SUBPOLAR"])
ok <- !is.na(ra)
cat(sprintf("Q4c 20-yr running means Sahel rain vs NATL_SUBPOLAR SST 1901-2019: r = %.2f (naive n %d, effective n about %d independent 20-yr blocks)\n",
    cor(ra[ok], rb[ok]), sum(ok), floor(length(JG)/20)))
cat(sprintf("   same with detrended running means: r = %.2f\n",
    cor(resid(lm(ra[ok] ~ yg[ok])), resid(lm(rb[ok] ~ yg[ok])))))
# Abbildung: oben der GPCC-Sahel-Regen mit 20-Jahre-Mittel, unten die CHIRPS-Bänder.
png(here::here("sahara", "out", "sahara_fig.png"), 2000, 1100, res = 200)
par(mfrow = c(2, 1), mar = c(3, 4, 2, 1))
plot(yg, JG, type = "l", col = "grey60", xlab = "", ylab = "JJAS rain (mm)",
    main = "Sahel (10-20N) JJAS rain, GPCC, with 20-yr mean")
lines(yg, ra, col = 2, lwd = 2)
plot(yrs, J$SAHEL, type = "l", xlab = "", ylab = "JJAS rain (mm)",
    main = "CHIRPS JJAS: Sahel (10-18N) black, southern Sahara (18-25N) blue x5",
    ylim = range(c(J$SAHEL, 5*J$SSAH)))
lines(yrs, 5*J$SSAH, col = 4)
abline(lm(J$SAHEL ~ yrs), col = 2, lty = 2)
dev.off()
