# 99b_ssa_vs_ml.R -- see PREREG_ssa_ml.md, part B. Run: Rscript 99b_ssa_vs_ml.R
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript harmonic_test/99b_ssa_vs_ml.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   out/alf_chain.rds
# Erzeugt: out/ssa_vs_ml_sim.rds; out/ssa_vs_ml_real.csv
# Vorher auszuführen: 99a_alf_chain.R
# ------------------------------------------------------------------------------------
# Schutzzeile: Skript 99a muss vorher gelaufen sein.
for (f in c("out/alf_chain.rds")) if (!file.exists(here::here("harmonic_test", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "out/alf_chain.rds" = "zuerst 99a_alf_chain.R ausführen"))
# Rssa (SSA), parallel (mehrere Kerne), splines (Spline-Basis).
suppressMessages({
  library(Rssa)
  library(parallel)
  library(splines)
})
# Fester Zufallsstart, auch für die Parallelrechnung.
set.seed(2026, kind = "L'Ecuyer-CMRG")
# Ergebnisse aus 99a: Zeitachse t, Reste der beiden Varianten (res59 mit Index als Periode, res758
# mit 75,8 Jahren) und die Anomalie.
ch <- readRDS(here::here("harmonic_test", "out", "alf_chain.rds"))
t <- ch$t
N <- length(t)
L <- floor(N/3)
tt <- (t - mean(t))/100
# Periode des stärksten Fourier-Gipfels einer Reihe, in Jahren (Monatsdaten).
fourier_per <- function(v) {
  f <- Mod(fft(c(v - mean(v), rep(0, 4*length(v)))))^2
  k <- which.max(f[2:(length(f) %/% 2)])
  length(c(v, rep(0, 4*length(v))))/k/12
}
# ML (white-noise errors = OLS) sinusoid scan; base = spline trend (df) + cos + sin
# Maximum-Likelihood-Sinus (hier gleich kleinste Quadrate): Periodenscan, die Periode mit der
# kleinsten Restquadratsumme. Optional mit Spline-Trend (base_df) davor.
ml_period <- function(y, tyr, base_df = 0, grid = seq(30, 130, by = .1)) {
  X0 <- if (base_df > 0) cbind(1, bs(tyr, df = base_df)) else matrix(1, length(y), 1)
  rss <- sapply(grid, function(p) {
    w <- 2*pi/p
    X <- cbind(X0, cos(w*tyr), sin(w*tyr))
    sum(lm.fit(X, y)$residuals^2)
  })
  grid[which.min(rss)]
}
# ESPRIT-Periode einer SSA-Komponentengruppe: von den Wurzeln die mit dem größten Betrag (am
# wenigsten gedämpft), ohne die Wahrheit zu kennen.
esprit_per <- function(s, g) {
  pe <- try(parestimate(s, groups = list(g), method = "esprit"), silent = TRUE)
  if (inherits(pe, "try-error")) return(NA_real_)
  p <- pe$periods
  m <- pe$moduli
  ok <- is.finite(p) & p > 0 & p < 1e5
  if (!any(ok)) return(NA_real_)
  p[ok][which.max(m[ok])]/12
}  # root with largest modulus, no knowledge of the truth
# ---- B2: real series
# B2: Echte Reihen. Vergleich der beiden Methoden (SSA/ESPRIT und ML) an den Resten und an der
# Anomalie. Stimmen sie überein?
tyr <- t
cat("=== B2: real series. Residuals of Richards+harmonic (P=75.8 yr) fit on Alf's trend.solar, and MED anomaly ===\n")
res <- list(resid758 = ch$res758, anomaly = ch$anomaly)
# Komponentengruppen: Paare (3-4, 4-5, ...), Dreiergruppen und 3-7.
grp <- list(pair34 = 3:4, pair45 = 4:5, pair56 = 5:6, pair67 = 6:7, pair89 = 8:9, trip456 = 4:6,
    trip345 = 3:5, trip567 = 5:7, grp3_7 = 3:7)
out <- NULL
for (nm in names(res)) {
  y <- res[[nm]]
  s <- ssa(y, L = L)
  rc <- reconstruct(s, groups = grp)
  for (g in names(grp)) {
    pe <- esprit_per(s, grp[[g]])
    comp <- as.numeric(rc[[g]])
    fp <- fourier_per(comp)
    pm_comp <- ml_period(comp, tyr, 0, seq(5, 130, by = .1))
    pm_dat <- ml_period(y, tyr, 8, seq(5, 130, by = .1))
    out <- rbind(out, data.frame(series = nm, group = g, size = length(grp[[g]]),
        esprit_yr = paste(round(pe, 1), collapse = "/"), fourier_comp_yr = round(fp, 1),
        ML_on_component_yr = pm_comp, ML_on_data_trend_removed_yr = pm_dat))
  }
}
print(out, row.names = FALSE)
write.csv(out, here::here("harmonic_test", "out", "ssa_vs_ml_real.csv"), row.names = FALSE)
# ---- B1: simulation
cat("\n=== B1: simulation (N =", N, "months, L =", L, ", 200 reps) ===\n")
# B1: Simulation. Bekannte Wahrheit: Trend plus Sinus bei 75,8 Jahren (S1), plus langsam schwankende
# Amplitude (S2), oder kein Sinus (S3), dazu AR(1)-Rauschen.
rsd <- sd(ch$res758)
trend <- -0.17 + (2.2 + 0.17)/(1 + exp(-0.103*(t - 2017)))
# Erzeugt eine simulierte Reihe je Szenario.
sim <- function(scen) {
  e <- as.numeric(arima.sim(list(ar = .5), N))
  e <- e/sd(e)*rsd*0.8
  sg <- switch(scen, S1 = .15*sin(2*pi*t/75.8 + runif(1, 0, 2*pi)),
      S2 = .15*(1 + .5*sin(2*pi*t/230 + runif(1, 0, 6.3)))*sin(2*pi*t/75.8 + runif(1, 0, 2*pi)), S3 = 0*t)
  trend + sg + e
}
# Eine Simulation: SSA rechnen, nach einem Eigenvektor-Paar mit ähnlichen Perioden zwischen 40 und
# 120 Jahren suchen (Regel ohne Kenntnis der Wahrheit), davon die ESPRIT-Periode schätzen; daneben
# die ML-Periode.
one <- function(scen) {
  y <- sim(scen)
  s <- ssa(y, L = L, neig = 14)
  U <- s$U[, 1:14]
  fp <- apply(U, 2, fourier_per)
  pm <- ml_period(y, t, 6)
  cand <- NULL
  for (k in 3:12) {
    if (fp[k] > 40 && fp[k] < 120 && fp[k + 1] > 40 && fp[k + 1] < 120) {
      w <- abs(wcor(s,
          groups = list(k, k + 1))[1, 2])
      if (w < .8) {
        cand <- c(cand, k)
      }
    }
  }  # w-corr small between members = they are not separable => pair-like? (see note)
  # rule without truth: the leading pair-like couple k=3..12 with both Fourier periods in 40-120 yr and similar to each other (<15 %), first by eigenvalue
  best <- NULL
  for (k in 3:12) if (is.null(best) && fp[k] > 40 && fp[k] < 120 && abs(fp[k] - fp[k + 1])/fp[k] < .15) best <- k
  if (is.null(best)) return(c(pair = NA, trip = NA, ml = pm))
  k <- best
  c(pair = esprit_per(s, c(k, k + 1)), trip = esprit_per(s, c(k, k + 1, k + 2)), ml = pm)
}
sigma_k <- function(s, k) s$sigma[k]
R <- list()
# 200 Wiederholungen je Szenario parallel. Verglichen wird, wie weit ESPRIT und ML von der wahren
# Periode (75,8) entfernt liegen und wie oft ein Paar überhaupt gefunden wird.
for (sc in c("S1", "S2", "S3")) {
  r <- do.call(rbind,
      mclapply(1:200, function(i) one(sc), mc.cores = max(1, detectCores() - 1)))
  R[[sc]] <- r
  d <- r[, "pair"] - r[, "ml"]
  found <- mean(!is.na(r[, "pair"]))
  cat(sprintf("%s: pair found in %.0f%% of runs; ESPRIT(pair): median %.1f, SD %.1f; ML: median %.1f, SD %.1f; median |ESPRIT-ML|/P = %.1f%%; share with |dP|>5%%: %.0f%%\n",
      sc, 100*found, median(r[, "pair"], na.rm = TRUE), sd(r[, "pair"], na.rm = TRUE),
      median(r[, "ml"]), sd(r[, "ml"]), 100*median(abs(d), na.rm = TRUE)/75.8,
      100*mean(abs(d) > .05*75.8, na.rm = TRUE)))
  cat(sprintf("     triple: ESPRIT median %.1f, SD %.1f\n", median(r[, "trip"], na.rm = TRUE),
      sd(r[, "trip"], na.rm = TRUE)))
}
saveRDS(R, here::here("harmonic_test", "out", "ssa_vs_ml_sim.rds"))
