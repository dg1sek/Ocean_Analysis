# 99i_ocean_54_57.R -- PREREG_ocean_54_57.md. Run: Rscript 99i_ocean_54_57.R (from harmonic_test/)
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript harmonic_test/99i_ocean_54_57.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   data/global_series.csv; data/regional_monthly_ersst.csv; data/solar/SN_d_tot_V2.0.csv (SILSO)
# Erzeugt: out/ocean_54_57_log.txt; out/ocean_54_57_results.csv
# Vorher auszuführen: nichts (läuft allein)
# ------------------------------------------------------------------------------------
# 99i: Gibt es in den Meeresreihen eine Linie bei 5,4 bis 5,7 Jahren, und hängt sie mit der Sonne
# zusammen? 13 Reihen mal 1000 Zufallsreihen. Schutzzeile: tägliche SILSO-Datei muss in data/solar
# liegen.
for (f in c("data/solar/SN_d_tot_V2.0.csv")) if (!file.exists(here::here("harmonic_test", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "data/solar/SN_d_tot_V2.0.csv" = "SILSO-Sonnenflecken laden"))
suppressMessages({
  library(mgcv)
  library(zoo)
})
set.seed(2026)
dir.create(here::here("harmonic_test", "out"), showWarnings = FALSE)
# Anzahl der Zufallsreihen je Meeresreihe.
M <- 1000
# ---- sun (as in 99h_solar_ssa.R) ----
# Sonnenreihe wie in 99h.
sn <- read.csv2(here::here("harmonic_test", "data", "solar", "SN_d_tot_V2.0.csv"), header = FALSE,
    col.names = c("year","month","day","dec_date","SN","SN_err","N_obs","Nr_st"), dec = ".")
sn$SN[sn$SN < 0] <- NA
sn$dec.yr <- sn$year + (sn$month - 1)/12 + sn$day/365.25
d <- sn[!is.na(sn$SN) & sn$SN > 0, ]
sp <- spline(x = d$dec.yr, y = d$SN, xout = seq(d$dec.yr[1], tail(d$dec.yr, 1), by = 1/365.24))
SP <- data.frame(dec.yr = sp$x, SP.intpl = pmax(sp$y, 0))
g <- mgcv::gam(SP.intpl ~ s(dec.yr, k = 60), data = SP, family = mgcv::negbin(1), scale = 1)
SP$fit <- exp(predict(g))
SP$dt.mnth <- as.numeric(as.yearmon(SP$dec.yr))
SPm <- aggregate(fit ~ dt.mnth, SP, mean)
SPm$idx <- round(SPm$dt.mnth*12)   # year*12 + (month-1)
# ---- ocean ----
# Meeresreihen: die 12 Regionen aus regional_test und die globale Reihe, auf Monatsindex gelegt.
oc <- read.csv(here::here("harmonic_test", "data", "regional_monthly_ersst.csv"))
gl <- read.csv(here::here("harmonic_test", "data", "global_series.csv"))
oc$idx <- oc$year*12 + oc$month - 1
gl$idx <- gl$year*12 + gl$month - 1
oc <- merge(oc, gl[, c("idx", "ersst")], by = "idx")
names(oc)[names(oc) == "ersst"] <- "GLOBAL"
# Namen der 13 Reihen.
ser <- c("NINO34","WPWP","SCS","SWPAC","TIND","MED","GOM","NWPAC","NPAC","NATL_SUBPOLAR",
    "NATL_SUBTROP","REDSEA","GLOBAL")
# Hochpass: gleitendes 20-Jahre-Mittel (241 Monate) abziehen. Die Enden werden NA.
hp <- function(x) {
  k <- 241
  m <- stats::filter(x, rep(1/k, k), sides = 2)
  r <- x - as.numeric(m)
  r
}   # 20-yr centred mean removed; ends become NA
# Bandpass per FFT: nur Frequenzen zwischen lo und hi Jahren Periode behalten.
bandpass <- function(x, lo, hi) {
  n <- length(x)
  X <- fft(x)
  f <- (0:(n - 1))/n*12
  f[f > 6] <- 12 - f[f > 6]
  keep <- f >= 1/hi & f <= 1/lo
  Re(fft(X*keep, inverse = TRUE))/n
}
# Linienstärke: höchster Gipfel des Periodogramms im Band geteilt durch den mittleren Untergrund in
# Nachbarbändern. Je höher, desto klarer die Linie.
rpeak <- function(x, lo, hi) {
  n <- length(x)
  w <- 0.5 - 0.5*cos(2*pi*(0:(n - 1))/(n - 1))
  nf <- 2^15
  X <- fft(c((x - mean(x))*w, rep(0, nf - n)))
  pw <- Mod(X)^2
  per <- 1/((0:(nf - 1))/nf*12 + 1e-12)
  inb <- per >= lo & per <= hi & (0:(nf - 1)) < nf/2
  Pc <- sqrt(lo*hi)
  fl <- ((per >= Pc/1.35 & per <= Pc/1.06) | (per >= Pc*1.06 & per <= Pc*1.35)) & (0:(nf - 1)) < nf/2
  max(pw[inb])/mean(pw[fl])
}
# Testband T = 5,4-5,7 Jahre; die Kontrollbänder C1 = 4,4-4,7 und C2 = 6,4-6,8 Jahre sollten keine
# Linie zeigen.
bands <- list(T = c(5.4, 5.7), C1 = c(4.4, 4.7), C2 = c(6.4, 6.8))
lags <- -24:24
# Größte Korrelation (Verschiebung bis 24 Monate) zwischen der bandpassgefilterten Meeresreihe und
# der Sonnenreihe.
maxcorr <- function(y, xs, mx = NULL) {
  by <- bandpass(y, 5.0, 6.2)
  r <- sapply(lags, function(L) {
    if (L >= 0) cor(by[(1 + L):length(by)],
        xs[1:(length(xs) - L)]) else cor(by[1:(length(by) + L)], xs[(1 - L):length(xs)])
  })
  list(max = max(abs(r)), lag = lags[which.max(abs(r))], r = r)
}
# Ausgaben auch in ocean_54_57_log.txt.
sink(here::here("harmonic_test", "out", "ocean_54_57_log.txt"), split = TRUE)
cat(sprintf("M = %d surrogates per series\n", M))
res <- list()
halves <- list()
# Je Meeresreihe: lücken schließen, Hochpass, AR-Modell anpassen, daraus 1000 Zufallsreihen ziehen,
# Linienstärke und Sonnen-Korrelation bei jeder bestimmen. p = Anteil der Zufallsreihen mit
# mindestens so großem Wert.
for (s in ser) {
  d0 <- oc[, c("idx", s)]
  names(d0)[2] <- "y"
  d0 <- d0[order(d0$idx), ]
  last <- max(which(!is.na(d0$y)))
  d0 <- d0[1:last, ]
  d0$y <- as.numeric(na.approx(d0$y, na.rm = FALSE, maxgap = 12))
  d0 <- d0[min(which(!is.na(d0$y))):nrow(d0), ]
  d1 <- merge(d0, SPm[, c("idx", "fit")], by = "idx")
  y <- hp(d1$y)
  ok <- !is.na(y)
  y <- y[ok]
  xsun <- d1$fit[ok]
  idx <- d1$idx[ok]
  n <- length(y)
  xs <- bandpass(xsun - mean(xsun), 5.0, 6.2)
  fitar <- ar(y, aic = TRUE, order.max = 24, method = "yule-walker")
  p <- fitar$order
  sdres <- sqrt(fitar$var.pred)
  ph <- fitar$ar
  sur <- function() {
    if (p == 0) rnorm(n, 0,
        sdres) else as.numeric(arima.sim(list(ar = ph), n = n, sd = sdres, n.start = 500))
  }
  obs <- sapply(bands, function(b) rpeak(y, b[1], b[2]))
  mc <- maxcorr(y, xs)
  nullR <- matrix(NA, M, 3)
  nullC <- numeric(M)
  for (m in 1:M) {
    z <- sur()
    nullR[m, ] <- sapply(bands, function(b) rpeak(z, b[1], b[2]))
    nullC[m] <- maxcorr(z, xs)$max
  }
  pR <- sapply(1:3, function(j) (1 + sum(nullR[, j] >= obs[j]))/(M + 1))
  pC <- (1 + sum(nullC >= mc$max))/(M + 1)
  # stability: best-lag correlation in two halves
  # Stabilität: Hat die Korrelation in beiden Hälften der Reihe dasselbe Vorzeichen?
  by <- bandpass(y, 5.0, 6.2)
  L <- mc$lag
  h <- floor(n/2)
  cc <- function(a, b) {
    if (L >= 0) cor(a[(1 + L):length(a)],
        b[1:(length(b) - L)]) else cor(a[1:(length(a) + L)], b[(1 - L):length(b)])
  }
  r1 <- cc(by[1:h], xs[1:h])
  r2 <- cc(by[(h + 1):n], xs[(h + 1):n])
  stable <- sign(r1) == sign(r2)
  res[[s]] <- data.frame(series = s, AR_p = p, n_months = n, R_T = obs[1], p_T = pR[1],
      R_C1 = obs[2], p_C1 = pR[2], R_C2 = obs[3], p_C2 = pR[3], maxcorr = mc$max,
      bestlag_mon = mc$lag, p_link = pC, r_half1 = r1, r_half2 = r2, stable = stable)
  cat(sprintf("%-14s AR(%2d) n=%d | O1 R_T %.2f p %.3f | C1 R %.2f p %.3f | C2 R %.2f p %.3f | O2 max|r| %.2f lag %+d mo p %.3f halves %+.2f/%+.2f\n",
      s, p, n, obs[1], pR[1], obs[2], pR[2], obs[3], pR[3], mc$max, mc$lag, pC, r1, r2))
}
R <- do.call(rbind, res)
rownames(R) <- NULL
write.csv(R, here::here("harmonic_test", "out", "ocean_54_57_results.csv"), row.names = FALSE)
# Bei 13 Tests gleichzeitig werden die p-Werte mit der Holm-Methode korrigiert, sonst wären einige
# Treffer schon aus Zufall zu erwarten.
R$pT_holm <- p.adjust(R$p_T, "holm")
R$plink_holm <- p.adjust(R$p_link, "holm")
cat("\n=== Summary (k of 13 with p < 0.05) ===\n")
kT <- sum(R$p_T < .05)
kC1 <- sum(R$p_C1 < .05)
kC2 <- sum(R$p_C2 < .05)
kL <- sum(R$p_link < .05 & R$stable)
cat(sprintf("O1 line: T %d, C1 %d, C2 %d  | Holm-adjusted p_T min %.3f\n", kT, kC1, kC2, min(R$pT_holm)))
cat(sprintf("O2 link with sun (p<0.05 and stable): %d | Holm-adjusted min p %.3f | unadjusted p<0.05 (any stability): %d\n",
    kL, min(R$plink_holm), sum(R$p_link < .05)))
# Entscheidung nach der Vorabregel: Linie vorhanden (korrigiertes p unter 0,05 und stärker als in
# den Kontrollbändern) und Zusammenhang mit der Sonne (korrigiertes p unter 0,05 und stabil).
O1 <- min(R$pT_holm) < .05 && kT > kC1 && kT > kC2
O2 <- any(R$plink_holm < .05 & R$stable) && kL > 0
cat(sprintf("\nDECISION: ocean line at 5.4-5.7 yr: %s; ocean linked to the sun at 5.4-5.7 yr: %s\n",
    if (O1) "YES" else "no evidence", if (O2) "YES" else "no evidence"))
sink()
