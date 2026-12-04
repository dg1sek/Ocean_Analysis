# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript harmonic_test/99d_pairrule.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   out/alf_chain.rds
# Erzeugt: (nur Ausgabe auf dem Bildschirm)
# Vorher auszuführen: 99a_alf_chain.R
# ------------------------------------------------------------------------------------
# 99d: Prüft die Regel, ein Komponentenpaar mit der größten w-Korrelation zu wählen, an simulierten
# Reihen mit bekanntem 75,8-Jahre-Sinus. Schutzzeile: 99a muss vorher gelaufen sein.
for (f in c("out/alf_chain.rds")) if (!file.exists(here::here("harmonic_test", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "out/alf_chain.rds" = "zuerst 99a_alf_chain.R ausführen"))
suppressMessages({
  library(Rssa)
  library(parallel)
  library(splines)
})
set.seed(2026, kind = "L'Ecuyer-CMRG")
ch <- readRDS(here::here("harmonic_test", "out", "alf_chain.rds"))
t <- ch$t
N <- length(t)
rsd <- sd(ch$res758)
trend <- -0.17 + (2.2 + 0.17)/(1 + exp(-0.103*(t - 2017)))
# ESPRIT-Periode einer Komponentengruppe (Wurzel mit größtem Betrag), in Jahren.
esp <- function(s, g) {
  pe <- try(parestimate(s, groups = list(g), method = "esprit"), silent = TRUE)
  if (inherits(pe, "try-error")) return(NA_real_)
  p <- pe$periods
  m <- pe$moduli
  ok <- is.finite(p) & p > 0 & p < 1e5
  if (!any(ok)) NA_real_ else p[ok][which.max(m[ok])]/12
}
# ML-Periode (kleinste Quadrate) mit Spline-Trend davor.
ml <- function(y, grid = seq(30, 130, by = .5)) {
  X0 <- cbind(1, bs(t, df = 6))
  grid[which.min(sapply(grid, function(p) {
    w <- 2*pi/p
    sum(lm.fit(cbind(X0, cos(w*t), sin(w*t)), y)$residuals^2)
  }))]
}
# Simulation: Trend plus Sinus mit 75,8 Jahren (S1) oder mit langsam schwankender Amplitude (S2),
# dazu AR(1)-Rauschen.
sim <- function(scen) {
  e <- as.numeric(arima.sim(list(ar = .5), N))
  e <- e/sd(e)*rsd*0.8
  ph <- runif(1, 0, 6.3)
  trend + (if (scen == "S1") .15*sin(2*pi*t/75.8 + ph) else .15*(1 + .5*sin(2*pi*t/230 + runif(1, 0,
      6.3)))*sin(2*pi*t/75.8 + ph)) + e
}
# Aus den Komponenten das Paar nehmen, dessen w-Korrelation am größten ist (am wenigsten trennbar),
# dann ESPRIT-Periode von Paar und Dreiergruppe; zum Vergleich die ML-Periode.
one <- function(scen, L) {
  y <- sim(scen)
  s <- ssa(y, L = L, neig = 14)
  W <- abs(wcor(s, groups = 1:13))
  U <- s$U[, 1:14]
  fp <- apply(U, 2, function(v) {
    f <- Mod(fft(c(v - mean(v), rep(0, 4*length(v)))))^2
    k <- which.max(f[2:(length(f) %/% 2)])
    length(c(v, rep(0, 4*length(v))))/k/12
  })
  ks <- Filter(function(k) fp[k] > 20 && fp[k + 1] > 20, 3:12)
  if (!length(ks)) return(c(pair = NA, trip = NA, ml = ml(y), k = NA))
  best <- ks[which.max(sapply(ks, function(k) W[k, k + 1]))]
  c(pair = esp(s, c(best, best + 1)), trip = esp(s, c(best, best + 1, best + 2)), ml = ml(y), k = best)
}
# Fensterlängen N/3 und N/2, je 100 Wiederholungen parallel. Ausgegeben: Median und Streuung der
# Periodenschätzung und wie oft sie um mehr als 5 % danebenliegt.
for (sc in c("S1", "S2")) for (Lf in c(3, 2)) {
  L <- floor(N/Lf)
  r <- do.call(rbind, mclapply(1:100, function(i) one(sc, L), mc.cores = 7))
  d <- (r[, "pair"] - r[, "ml"])/75.8
  cat(sprintf("%s L=N/%d (%.0f yr): ESPRIT pair median %.1f (SD %.1f, found %d/100) | triple median %.1f (SD %.1f) | ML median %.1f (SD %.1f) | median |pair-ML|/P = %.1f%% | share |pair-ML|>5%%: %.0f%%\n",
      sc, Lf, L/12, median(r[, "pair"], na.rm = T), sd(r[, "pair"], na.rm = T),
      sum(!is.na(r[, "pair"])), median(r[, "trip"], na.rm = T), sd(r[, "trip"], na.rm = T),
      median(r[, "ml"]), sd(r[, "ml"]), 100*median(abs(d), na.rm = T),
      100*mean(abs(d) > .05, na.rm = T)))
}
