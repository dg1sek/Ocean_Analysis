# 101_sahara_alf.R -- see PREREG_sahara.md, Addition 2. Run: Rscript 101_sahara_alf.R (needs the GPCC file path as in 100_sahara.R)
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript sahara/101_sahara_alf.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   ../harmonic_test/data/regional_monthly_ersst.csv; ../harmonic_test/data/solar/SN_d_tot_V2.0.csv (SILSO); GPCC-Datei (GPCC_FILE, Standard data/gpcc_v2020_1x1.nc)
# Erzeugt: (nur Ausgabe auf dem Bildschirm)
# Vorher auszuführen: nichts (läuft allein)
# ------------------------------------------------------------------------------------
# 101: Alfs Fragen zum Sahel-Regen (Ergänzung 2 der Vorabfestlegung): Zusammenhang mit der Sonne
# (Q6a, Q6b), mit einer 75,8-Jahre-Schwingung (Q6c) und mit dem Mittelmeer (Q6d).
suppressMessages(library(ncdf4))
set.seed(2026)
# Pfad der GPCC-Regendatei (über GPCC_FILE änderbar).
GP <- Sys.getenv("GPCC_FILE", here::here("sahara", "data", "gpcc_v2020_1x1.nc"))   # GPCC v2020 1 deg, see README
# Schutzzeile: Die GPCC-Datei ist nicht im Repo.
if (!file.exists(GP)) stop("Datei fehlt: ", GP, " -- GPCC v2020 1 Grad laden (siehe sahara/README) oder Pfad per GPCC_FILE angeben")
sst <- read.csv(here::here("harmonic_test", "data", "regional_monthly_ersst.csv"))
# Trägheit einer Reihe (Autokorrelation).
ar1 <- function(x) {
  x <- x - mean(x)
  sum(x[-1]*x[-length(x)])/sum(x^2)
}
# Korrelation mit p-Wert; die effektive Zahl unabhängiger Jahre ne berücksichtigt die Trägheit.
corr_ne <- function(x, y) {
  r <- cor(x, y)
  n <- length(x)
  a <- max(0, ar1(x))*max(0, ar1(y))
  ne <- max(3, n*(1 - a)/(1 + a))
  tt <- r*sqrt((ne - 2)/(1 - r^2))
  c(r = r, n_eff = ne, p = 2*pt(-abs(tt), ne - 2))
}
# GPCC-Regen im Band 10-20 N, zwei Teile (17 W-0 und 0-40 E) zusammengesetzt; flächengewichtetes
# Monatsmittel; R = Regen Juni-September je Jahr 1901-2019, Rd = ohne linearen Trend.
g <- nc_open(GP)
ga <- g$dim$lat$vals
gt <- as.Date(g$dim$time$vals, origin = "1800-01-01")
la_i <- which(ga >= 10 & ga <= 20)
G1 <- ncvar_get(g, "precip", start = c(1, min(la_i), 1), count = c(41, length(la_i), -1))
G2 <- ncvar_get(g, "precip", start = c(344, min(la_i), 1), count = c(17, length(la_i), -1))
nc_close(g)
GG <- array(NA_real_, c(58, dim(G1)[2], dim(G1)[3]))
GG[1:17, , ] <- G2
GG[18:58, , ] <- G1
w <- cos(ga[la_i]*pi/180)
mm <- apply(GG, 3, function(m) {
  m[m < 0 | m > 5000] <- NA
  weighted.mean(m, matrix(rep(w, each = nrow(m)), nrow(m)), na.rm = TRUE)
})
gy <- as.integer(format(gt, "%Y"))
gm <- as.integer(format(gt, "%m"))
yg <- 1901:2019
R <- sapply(yg, function(y) sum(mm[gy == y & gm %in% 6:9]))
Rd <- resid(lm(R ~ yg))
# Tägliche Sonnenflecken (SILSO), zu Jahresmitteln gemittelt.
sn <- read.csv2(here::here("harmonic_test", "data", "solar", "SN_d_tot_V2.0.csv"), header = FALSE,
    col.names = c("y", "m", "d", "dd", "SN", "e", "n", "s"), dec = ".")
sn$SN[sn$SN < 0] <- NA
SNa <- tapply(sn$SN, sn$y, mean, na.rm = TRUE)
SNy <- SNa[as.character(yg)]
# Q6a: Korrelation Sahel-Regen (ohne Trend) mit der Sonnenfleckenzahl, wobei die Sonne um 0 bis 4
# Jahre vorausläuft.
cat("=== Q6a Sahel rain (detrended) vs annual sunspot number, sun leads by lag years ===\n")
q <- NULL
for (L in 0:4) {
  i <- (1 + L):length(yg)
  a <- corr_ne(Rd[i], as.numeric(SNy[i - L]))
  q <- rbind(q, data.frame(lag = L, r = round(a["r"], 2), n_eff = round(a["n_eff"], 0),
      p = signif(a["p"], 2)))
}
print(q, row.names = FALSE)
# Gipfel im Periodogramm innerhalb eines Periodenbereichs (Stärke und Periode).
pgb <- function(x, lo, hi) {
  x <- x - mean(x)
  n <- length(x)
  f <- Mod(fft(c(x, rep(0, 7*n))))^2
  fr <- (0:(length(f) - 1))/length(f)
  per <- 1/fr[-1]
  ok <- per >= lo & per <= hi
  c(max(f[-1][ok]), per[ok][which.max(f[-1][ok])])
}
# AR(1)-Zufallsreihen mit derselben Trägheit und Streuung wie die Daten: Vergleichsmaßstab für alle
# p-Werte.
sur <- function(x, n = 1000) {
  ph <- ar1(x)
  s <- sd(x)*sqrt(1 - ph^2)
  replicate(n, as.numeric(stats::filter(rnorm(length(x) + 100, 0, s), ph, method = "recursive"))[-(1:100)])
}
# Q6b: Gibt es im Regen einen Gipfel im Schwabe-Band (9 bis 13 Jahre) über dem Rauschen?
ob <- pgb(Rd, 9, 13)
S <- sur(Rd)
ps <- apply(S, 2, function(e) pgb(e - mean(e), 9, 13)[1])
cat(sprintf("\nQ6b 9-13 yr band of detrended Sahel rain: max at %.1f yr, AR(1) phi %.2f, p = %.3f\n",
    ob[2], ar1(Rd), mean(ps >= ob[1])))
# Sinus mit fester Periode 75,8 Jahren plus linearem Trend anpassen: AIC-Gewinn, Amplitude, Jahr des
# Maximums, erklärter Anteil der Varianz.
fit75 <- function(y, P = 75.8, t = yg) {
  X0 <- cbind(1, t)
  w <- 2*pi/P
  X1 <- cbind(X0, cos(w*t), sin(w*t))
  f0 <- lm.fit(X0, y)
  f1 <- lm.fit(X1, y)
  n <- length(y)
  co <- f1$coefficients
  list(gain = n*log(sum(f0$residuals^2)/sum(f1$residuals^2)) - 4, amp = sqrt(co[3]^2 + co[4]^2),
      phase_year = {
        ph <- atan2(co[4], co[3])
        ((ph/w) %% P)
      }, r2 = 1 - sum(f1$residuals^2)/sum(f0$residuals^2))
}
# Q6c: Sahel-Regen mit 75,8 Jahren; p aus 1000 Zufallsreihen. Dasselbe mit der Mittelmeertemperatur
# (Juni-September) im selben Zeitraum und der Phasenunterschied der Maxima.
fr <- fit75(R)
gn <- apply(sur(Rd, 1000), 2, function(e) fit75(e)$gain)
cat(sprintf("\nQ6c Sahel rain, fixed 75.8-yr sinus 1901-2019: amplitude %.1f mm (mean %.0f), extra variance %.1f%%, AIC gain %.1f, p vs AR(1) surrogates = %.3f; maximum of fitted wave at year %.0f (+k*75.8)\n",
    fr$amp, mean(R), 100*fr$r2, fr$gain, mean(gn >= fr$gain),
    (yg[1] + (fr$phase_year - yg[1] %% 75.8) %% 75.8)))
M <- sapply(yg, function(y) mean(sst$MED[sst$year == y & sst$month %in% 6:9]))
fm <- fit75(M)
gm2 <- apply(sur(resid(lm(M ~ yg)), 1000), 2, function(e) fit75(e)$gain)
cat(sprintf("     MED JJAS SST same window: amplitude %.2f K, extra variance %.1f%%, AIC gain %.1f, p = %.3f\n",
    fm$amp, 100*fm$r2, fm$gain, mean(gm2 >= fm$gain)))
dph <- ((fr$phase_year - fm$phase_year + 75.8/2) %% 75.8) - 75.8/2
cat(sprintf("     phase difference (Sahel rain maximum minus MED maximum): %.1f yr (0 = in step, +-37.9 = antiphase)\n",
    dph))
# Q6d: 20-Jahre-Mittel von Regen und Mittelmeer; nur etwa 6 unabhängige Blöcke.
run <- function(x, k = 20) stats::filter(x, rep(1/k, k), sides = 2)
a <- run(Rd)
b <- run(resid(lm(M ~ yg)))
ok <- !is.na(a)
cat(sprintf("\nQ6d 20-yr running means (detrended) Sahel rain vs MED SST: r = %.2f, about 6 independent blocks\n",
    cor(a[ok], b[ok])))
# Kontrolle: Wie gut ist 75,8 Jahre im Vergleich zu anderen Perioden zwischen 40 und 150 Jahren?
# Wenn viele Perioden ähnlich gut passen, ist der Gipfel nichts Besonderes.
cat("\n=== Control: AIC gain profile over fixed periods (detrended linear + cos/sin) ===\n")
Pg <- seq(40, 150, by = 2.5)
gR <- sapply(Pg, function(P) fit75(R, P)$gain)
gM <- sapply(Pg, function(P) fit75(M, P)$gain)
tb <- data.frame(period = Pg, gain_SahelRain = round(gR, 1), gain_MED = round(gM, 1))
print(tb[tb$period %in% c(40, 50, 60, 70, 75, 77.5, 80, 90, 100, 110, 120, 130, 150), ], row.names = FALSE)
cat(sprintf("Sahel rain: best fixed period in 40-150 = %.1f yr (gain %.1f); 75.8 yr gain %.1f; rank of 75.8 among %d grid periods: %d (with 77.5 as nearest grid point: %d)\n",
    Pg[which.max(gR)], max(gR), fr$gain, length(Pg), rank(-gR)[Pg == 75], rank(-gR)[Pg == 77.5]))
# Look-elsewhere-Effekt: Wurde die Periode erst aus dem Bereich 60-100 gewählt, muss das Rauschen
# dieselbe Suche machen. p für den größten Gewinn über alle Perioden, mit AR(1)- und AR(2)-Rauschen.
mx <- function(y) max(sapply(seq(60, 100, by = 2.5), function(P) fit75(y, P)$gain))
obm <- mx(R - 0)
S1 <- sur(Rd, 500)
mm1 <- apply(S1, 2, mx)
cat(sprintf("look-elsewhere (max gain over 60-100 yr): data %.1f, AR(1) surrogates p = %.3f\n", obm,
    mean(mm1 >= obm)))
a2 <- ar(Rd, order.max = 2, aic = FALSE, method = "yule-walker")
S2 <- replicate(500, as.numeric(arima.sim(list(ar = a2$ar), length(Rd), sd = sqrt(a2$var.pred))))
mm2 <- apply(S2, 2, function(e) mx(e))
cat(sprintf("AR(2) null (phi = %s): p = %.3f\n", paste(round(a2$ar, 2), collapse = "/"), mean(mm2 >= obm)))
