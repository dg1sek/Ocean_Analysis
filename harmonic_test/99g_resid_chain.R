# 99g_resid_chain.R -- PREREG_ssa_ml.md part D. Run: Rscript 99g_resid_chain.R
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript harmonic_test/99g_resid_chain.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   out/alf_chain.rds; out/knots.rds
# Erzeugt: out/resid_surrogates.csv; out/resid_knot_shift.csv
# Vorher auszuführen: 99a_alf_chain.R
# ------------------------------------------------------------------------------------
# Schutzzeile: 99a muss vorher gelaufen sein (liefert alf_chain.rds und die Knoten knots.rds).
for (f in c("out/alf_chain.rds", "out/knots.rds")) if (!file.exists(here::here("harmonic_test", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "out/alf_chain.rds" = "zuerst 99a_alf_chain.R ausführen", "out/knots.rds" = "zuerst 99a_alf_chain.R ausführen (diese Fassung speichert die Knoten)"))
# Rssa (SSA), minpack.lm (nichtlineare Anpassung), splines, itsmr, parallel.
suppressMessages({
  library(Rssa)
  library(minpack.lm)
  library(splines)
  library(itsmr)
  library(parallel)
})
set.seed(2026, kind = "L'Ecuyer-CMRG")
ch <- readRDS(here::here("harmonic_test", "out", "alf_chain.rds"))
t <- ch$t
N <- length(t)
L <- floor(N/3)
anom <- ch$anomaly
# knots from 99a log: recompute from solar file as in 99a (reuse cached knots if present)
# Knoten (Sonnenminima) aus 99a.
kn <- readRDS(here::here("harmonic_test", "out", "knots.rds"))
ctl <- nls.lm.control(maxiter = 500)
tf <- function(...) tryCatch(suppressWarnings(nlsLM(...)), error = function(e) NULL)
w <- 2*pi/75.8
# Alfs ganze Kette auf eine beliebige Reihe y: Spline mit den Knoten als solarer Trend, dann
# logistisch, dann Richards mit festem B, dann plus Sinus mit 75,8 Jahren. Ergebnis: Reste und
# Restquadratsumme.
chain <- function(y, knots) {
  ts <- as.numeric(predict(lm(y ~ bs(t, knots = knots, degree = 3))))
  d <- data.frame(t = t, y = ts, cw = cos(w*t), sw = sin(w*t))
  m1 <- tf(y ~ A + (K - A)/(1 + exp(-B*(t - t0))), d,
      start = list(A = min(ts), K = max(ts) + .5, B = .1, t0 = median(t)), control = ctl)
  if (is.null(m1)) return(NULL)
  d$bf <- coef(m1)[["B"]]
  p1 <- coef(m1)
  m2 <- tf(y ~ A + (K - A)/(1 + nu*exp(-bf*(t - t0)))^(1/nu), d, start = list(A = p1[["A"]], K = p1[["K"]],
      nu = 1, t0 = p1[["t0"]]),
      lower = c(A = -3, K = .2, nu = .05, t0 = min(t)),
      upper = c(A = 1, K = 8, nu = 10, t0 = max(t) + 50), control = ctl)
  if (is.null(m2)) return(NULL)
  p2 <- coef(m2)
  m3 <- tf(y ~ A + (K - A)/(1 + nu*exp(-bf*(t - t0)))^(1/nu) + alpha*cw + beta*sw, d,
      start = list(A = p2[["A"]], K = p2[["K"]],
          nu = p2[["nu"]],
          t0 = p2[["t0"]],
          alpha = .02, beta = .02),
      lower = c(A = -3, K = .2, nu = .05, t0 = min(t), alpha = -2, beta = -2),
      upper = c(A = 1, K = 8, nu = 10, t0 = max(t) + 50, alpha = 2, beta = 2),
      control = nls.lm.control(maxiter = 500, ftol = 1e-8, ptol = 1e-8))
  if (is.null(m3)) return(NULL)
  list(res = resid(m3), trend = ts, coef = coef(m3), rss = sum(resid(m3)^2))
}
# Periode des stärksten Fourier-Gipfels, in Jahren.
fp <- function(v) {
  f <- Mod(fft(c(v - mean(v), rep(0, 4*length(v)))))^2
  k <- which.max(f[2:(length(f) %/% 2)])
  length(c(v, rep(0, 4*length(v))))/k/12
}
# SSA der Reste: Anteile der Komponenten, Perioden der Eigenvektoren, Anteil der Komponenten 3-7 und
# die dominante Periode unter 3 bis 8.
summ <- function(r) {
  s <- ssa(r, L = L, neig = 14)
  sh <- 100*s$sigma[1:12]^2/sum(s$sigma^2)
  per <- apply(s$U[, 1:12], 2, fp)
  list(s = s, share = sh, per = per, share37 = sum(sh[3:7]), dom = per[3:8][which.max(sh[3:8])])
}
# ESPRIT-Periode einer Komponentengruppe (Wurzel mit größtem Betrag).
esp <- function(s, g) {
  pe <- try(parestimate(s, groups = list(g), method = "esprit"), silent = TRUE)
  if (inherits(pe, "try-error")) return(NA_real_)
  p <- pe$periods
  m <- pe$moduli
  ok <- is.finite(p) & p > 0 & p < 1e5
  if (!any(ok)) NA_real_ else p[ok][which.max(m[ok])]/12
}
# D1: Die echte Kette. Die Reste müssten mit denen aus 99a übereinstimmen (Kontrolle). Dann SSA der
# Reste, ESPRIT für Alfs Gruppen und Paare mit hoher w-Korrelation.
cat("=== D1 real chain (period fixed 75.8) ===\n")
R0 <- chain(anom, kn)
cat(sprintf("RSS %.3f (99a: 17.351); max|res - res758| = %.4f\n", R0$rss, max(abs(R0$res - ch$res758))))
S0 <- summ(R0$res)
cat("variance share of components 1-12 (%):", round(S0$share, 1),
    "\nFourier period of eigenvectors 3-12 (yr):", round(S0$per[3:12], 1), "\n")
grp <- list(`1:2` = 1:2, `3:7` = 3:7, `4:6` = 4:6, `8:9` = 8:9)
cat("ESPRIT (largest-modulus root) of his groups on the RESIDUAL SSA (yr):",
    paste(names(grp), sapply(grp, function(g) round(esp(S0$s, g), 1)), sep = "=", collapse = "  "), "\n")
W <- abs(wcor(S0$s, groups = 1:12)[1:12, 1:12])
diag(W) <- 0
cat("pairs/triples with |wcor| > 0.8 among components 1-12:\n")
idx <- which(W > .8 & upper.tri(W), arr.ind = TRUE)
print(if (nrow(idx)) data.frame(i = idx[, 1], j = idx[, 2], wcor = round(W[idx], 2)) else "none")
cat("\n=== D2a knot shift on the real anomaly ===\n")
# D2a: Knoten verschieben (0, 3, 5,5 Jahre). Wenn die "Schwingung in den Resten" nur von der Lage
# der Knoten abhängt, ändert sie sich mit der Verschiebung.
sh <- NULL
for (dk in c(0, 3, 5.5)) {
  R <- chain(anom, kn + dk)
  if (is.null(R)) next
  S <- summ(R$res)
  sh <- rbind(sh, data.frame(shift_yr = dk, RSS = round(R$rss, 2),
      dominant_period_3to8 = round(S$dom, 1), share_3to7 = round(S$share37, 1),
      esprit_3_7 = round(esp(S$s, 3:7), 1), periods_3_8 = paste(round(S$per[3:8], 1), collapse = "/")))
}
print(sh, row.names = FALSE)
write.csv(sh, here::here("harmonic_test", "out", "resid_knot_shift.csv"), row.names = FALSE)
cat("\n=== D2b 100 surrogates (Richards trend + AR(1), no oscillation) ===\n")
# D2b: Vergleich mit 100 Zufallsreihen, die nur einen Richards-Trend plus AR(1)-Rauschen enthalten,
# keine Schwingung. Dieselbe Kette wird auf jede angewendet.
r0 <- anom - R0$trend
ph <- sum(r0[-1]*r0[-N])/sum(r0^2)
sdi <- sd(r0)*sqrt(1 - ph^2)
cat(sprintf("AR(1) of anomaly minus trend.solar: phi %.2f, sd %.3f\n", ph, sd(r0)))
mtr <- tf(y ~ A + (K - A)/(1 + exp(-B*(t - t0))), data.frame(t = t, y = R0$trend),
    start = list(A = -.2, K = 2, B = .1, t0 = 2017), control = ctl)
tr <- predict(mtr)
# Eine Zufallsreihe durch die ganze Kette schicken und Anteil 3-7, dominante Periode und
# Restquadratsumme zurückgeben.
one <- function(i) {
  e <- as.numeric(stats::filter(rnorm(N + 200, 0, sdi), ph,
      method = "recursive"))[-(1:200)]
  R <- chain(tr + e, kn)
  if (is.null(R)) return(c(NA, NA, NA))
  S <- summ(R$res)
  c(S$share37, S$dom, R$rss)
}
# 100 Zufallsreihen parallel. Vergleich: Wie viel Varianz steckt bei den Zufallsreihen in den
# Komponenten 3-7, und wie oft liegt die dominante Periode nahe der echten?
sg <- do.call(rbind, mclapply(1:100, one, mc.cores = 7))
sg <- sg[complete.cases(sg), , drop = FALSE]
cat("converged surrogates:", nrow(sg), "\n")
cat(sprintf("share of variance in components 3-7: real %.1f%%; surrogates median %.1f%% (5-95%%: %.1f-%.1f)\n",
    S0$share37, median(sg[, 1]), quantile(sg[, 1], .05), quantile(sg[, 1], .95)))
cat(sprintf("dominant eigenvector period (components 3-8): real %.1f yr; surrogates median %.1f yr (5-95%%: %.1f-%.1f); share of surrogates within 20%% of real: %.0f%%\n",
    S0$dom, median(sg[, 2]), quantile(sg[, 2], .05), quantile(sg[, 2], .95),
    100*mean(abs(sg[, 2] - S0$dom)/S0$dom < .2)))
write.csv(sg, here::here("harmonic_test", "out", "resid_surrogates.csv"), row.names = FALSE)
