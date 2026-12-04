# Maximum-likelihood sinusoid scan (4-150 yr, quadratic trend, AR(1) errors) per latitude band, annual means 1850-2025, with AR(1) surrogate null. Design: PREREG_latitude.md.
# ---- Reihenfolge und Dateien (Stand 2026-12-04) ----------------------------------------
# Start: Rscript latitude_test/41_latitude_sinus_scan.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt),
#        oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here
#        (oder .Rproj); das Paket 'here' muss installiert sein.
# Liest:   data/latband_monthly_ersst.csv; R/alf_tools.R
# Erzeugt: out/lat_scan_results.csv; out/lat_scan_fig.png
# Vorher auszuführen: 39_make_latbands.R (nur falls data/latband_monthly_ersst.csv fehlt)
# ------------------------------------------------------------------------------------
# Alfs Funktionen sin_scan() und null_scan().
source(here::here("latitude_test", "R", "alf_tools.R"))   # sin_scan(), null_scan() (Alf's steps as functions)
d <- read.csv(here::here("latitude_test", "data", "latband_monthly_ersst.csv"), check.names = FALSE)
# Breitenbänder aus der Tabelle von Skript 39.
bands <- setdiff(names(d), c("year", "month"))
# Perioden 4 bis 150 Jahre in Schritten von 0,5.
Ps <- seq(4, 150, 0.5)
# Fester Zufallsstart.
set.seed(20261127)
# Jahresmittel, nur Jahre mit allen 12 Monaten.
ann <- function(v) {
  ok <- tapply(!is.na(v), d$year, sum) == 12
  a <- tapply(v, d$year, mean)
  data.frame(year = as.integer(names(a)), v = as.numeric(a))[ok, ]
}
res <- list()
png(here::here("latitude_test", "out", "lat_scan_fig.png"), 1800, 1000, res = 150)
par(mfrow = c(2, 3), mar = c(4, 4.2, 3, 1))
# Je Band: Sinus-Scan (quadratischer Trend, AR(1)-Fehler), Rauschtest mit 300 Zufallsreihen (p und
# 95-%-Schwelle) und zusätzlich der beste Sinus nur im Bereich 60 bis 100 Jahre.
for (b in bands) {
  a <- ann(d[[b]])
  a <- a[a$year <= 2025, ]
  s <- sin_scan(a$v, a$year, Ps, 2)
  j <- which.max(s$dAIC)
  nl <- null_scan(a$v, a$year, Ps, 2, nsim = 300)
  p <- mean(nl$best >= s$dAIC[j])
  q95 <- quantile(nl$best, .95)
  j80 <- which.min(abs(s$period - 80))
  w <- s$period >= 60 & s$period <= 100
  j6 <- which(w)[which.max(s$dAIC[w])]
  res[[b]] <- data.frame(band = b, n_years = nrow(a), best_period = s$period[j], amp_K = s$amp[j],
      AIC_gain = s$dAIC[j], null_q95 = q95, p = p, best_60_100 = s$period[j6], amp_60_100 = s$amp[j6],
      AIC_gain_60_100 = s$dAIC[j6], phi = s$phi[1])
  cat(sprintf("%-7s n=%d  best %.1f yr, %.2f K, AIC gain %.1f (null 95%% %.1f, p = %.3f); best in 60-100 yr: %.1f yr, %.2f K, gain %.1f\n",
      b, nrow(a), s$period[j], s$amp[j], s$dAIC[j], q95, p, s$period[j6], s$amp[j6], s$dAIC[j6]))
  # Grafik je Band: AIC-Gewinn über der Periode, gestrichelt die 95-%-Rauschschwelle, grau punktiert
  # 80 Jahre.
  plot(s$period, s$dAIC, type = "l", log = "x", xlab = "period (yr)", ylab = "AIC gain", main = b,
      ylim = c(-8, max(20, s$dAIC[j] + 2)))
  abline(h = q95, lty = 2)
  abline(v = 80, col = "grey70", lty = 3)
}
dev.off()
# Ergebnistabelle aller Bänder speichern.
R <- do.call(rbind, res)
write.csv(R, here::here("latitude_test", "out", "lat_scan_results.csv"), row.names = FALSE)
cat("Done.\n")
