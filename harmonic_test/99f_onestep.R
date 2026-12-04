# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript harmonic_test/99f_onestep.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   out/alf_chain.rds
# Erzeugt: out/onestep_profile_K8.csv; out/onestep_profile_K50.csv
# Vorher auszuführen: 99a_alf_chain.R
# ------------------------------------------------------------------------------------
# 99f: Was passiert, wenn man Richards-Kurve und Sinus in EINEM Schritt anpasst (statt in drei
# Schritten wie in Alfs Kette)? Schutzzeile: 99a muss vorher gelaufen sein.
for (f in c("out/alf_chain.rds")) if (!file.exists(here::here("harmonic_test", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "out/alf_chain.rds" = "zuerst 99a_alf_chain.R ausführen"))
suppressMessages(library(minpack.lm))
ch <- readRDS(here::here("harmonic_test", "out", "alf_chain.rds"))
t <- ch$t
# Angepasst wird die "solare Trendkurve" aus 99a, mit festem Sinus von 75,8 Jahren (cw, sw = Kosinus
# und Sinus dieser Periode).
y <- ch$trend.solar
w <- 2*pi/75.8
d <- data.frame(t = t, y = y, cw = cos(w*t), sw = sin(w*t))
ctl <- nls.lm.control(maxiter = 1000, ftol = 1e-12, ptol = 1e-12)
tf <- function(...) tryCatch(suppressWarnings(nlsLM(...)), error = function(e) NULL)
# C1: Ein-Schritt-Anpassung mit vielen Startwerten (nu, K, B). Die beste Restquadratsumme (rss)
# zuerst. K darf höchstens Kmax werden.
run <- function(Kmax) {
  res <- NULL
  for (nu0 in c(.3, .6, 1.5, 3, 6)) for (K0 in c(2, 4, 8, 15)) for (B0 in c(.03, .06, .1, .15,
      .25)) {
        K0c <- min(K0,
            Kmax)
        m <- tf(y ~ A + (K - A)/(1 + nu*exp(-B*(t - t0)))^(1/nu) + alpha*cw + beta*sw, d,
            start = list(A = -.17, K = K0c, nu = nu0, B = B0, t0 = 2017, alpha = .02, beta = .02),
            lower = c(A = -3, K = .2, nu = .05, B = .001, t0 = 1850, alpha = -2, beta = -2),
            upper = c(A = 1, K = Kmax, nu = 10, B = 2, t0 = 2250, alpha = 2, beta = 2), control = ctl)
        if (!is.null(m)) res <- rbind(res, c(rss = sum(resid(m)^2), coef(m)))
      }
  res[order(res[, 1]), ]
}
# Vergleichswert: Restquadratsumme 17,351 der Drei-Schritt-Kette aus 99a, dort mit B = 0,103.
cat("C1 two-step reference RSS 17.351 (99a), B = 0.103\n")
# C2: Profil über B. Für jedes feste B von 0,01 bis 0,40 die beste Anpassung der übrigen Parameter.
# Zeigt, ob B überhaupt eindeutig bestimmt ist.
prof <- function(Kmax) {
  out <- NULL
  for (B in seq(.01, .40, by = .01)) {
    best <- NULL
    for (nu0 in c(.3, .6, 1.5, 3)) for (K0 in c(2, 4, 8)) {
      K0c <- min(K0, Kmax)
      d$B <- B
      m <- tf(y ~ A + (K - A)/(1 + nu*exp(-B*(t - t0)))^(1/nu) + alpha*cw + beta*sw, d,
          start = list(A = -.17, K = K0c, nu = nu0, t0 = 2017, alpha = .02, beta = .02),
          lower = c(A = -3, K = .2, nu = .05, t0 = 1850, alpha = -2, beta = -2),
          upper = c(A = 1, K = Kmax, nu = 10, t0 = 2250, alpha = 2, beta = 2), control = ctl)
      if (!is.null(m)) {
        rr <- sum(resid(m)^2)
        if (is.null(best) || rr < best[1]) best <- c(rss = rr, coef(m))
      }
    }
    if (!is.null(best)) out <- rbind(out, c(B = B, best))
  }
  out
}
# Zwei Obergrenzen für K (8 und 50 K) durchrechnen, jeweils Profil speichern.
for (Km in c(8, 50)) {
  pr <- prof(Km)
  i <- which.min(pr[, "rss"])
  cat(sprintf("\nC2 profile over B, K <= %d: %d of 40 B values converged; best RSS %.3f at B = %.2f\n",
      Km, nrow(pr), pr[i, "rss"], pr[i, "B"]))
  print(round(pr[i, ], 3))
  show <- pr[pr[, "B"] %in% c(.02, .05, .08, .10, .11, .15, .20, .30, .40), c("B", "rss", "K", "nu", "t0")]
  print(round(show, 3))
  write.csv(pr, sprintf(here::here("harmonic_test", "out", "onestep_profile_K%d.csv"), Km), row.names = FALSE)
}
# two-step C1 re-fit for the residual check
# Die Drei-Schritt-Kette noch einmal, um die Residuen zu prüfen: Schritt 1 logistisch ...
m1 <- tf(y ~ A + (K - A)/(1 + exp(-B*(t - t0))), d,
    start = list(A = min(y), K = max(y) + .5, B = .1, t0 = median(t)),
    control = nls.lm.control(maxiter = 500))
bf <- coef(m1)[["B"]]
d$bf <- bf
# ... Schritt 2 Richards mit festem B ...
m2 <- tf(y ~ A + (K - A)/(1 + nu*exp(-bf*(t - t0)))^(1/nu), d, start = list(A = coef(m1)[["A"]],
    K = coef(m1)[["K"]],
    nu = 1, t0 = coef(m1)[["t0"]]),
    lower = c(A = -3, K = .2, nu = .05, t0 = min(t)),
    upper = c(A = 1, K = 8, nu = 10, t0 = max(t) + 50), control = nls.lm.control(maxiter = 500))
# ... Schritt 3 plus Sinus.
m3 <- tf(y ~ A + (K - A)/(1 + nu*exp(-bf*(t - t0)))^(1/nu) + alpha*cw + beta*sw, d,
    start = list(A = coef(m2)[["A"]], K = coef(m2)[["K"]],
        nu = coef(m2)[["nu"]],
        t0 = coef(m2)[["t0"]],
        alpha = .02, beta = .02),
    lower = c(A = -3, K = .2, nu = .05, t0 = min(t), alpha = -2, beta = -2),
    upper = c(A = 1, K = 8, nu = 10, t0 = max(t) + 50, alpha = 2, beta = 2),
    control = nls.lm.control(maxiter = 500, ftol = 1e-8, ptol = 1e-8))
r <- resid(m3)
cat(sprintf("\nC1 refit RSS %.3f; summary p-values:\n", sum(r^2)))
print(round(coef(summary(m3)), 4))
# C3: Autokorrelation der Residuen (Lag 1 und 12) und Durbin-Watson-Zahl (nahe 2 = unkorreliert,
# nahe 0 = stark korreliert). Die p-Werte der Anpassung nehmen unabhängige Fehler an und sind bei
# korrelierten Residuen zu optimistisch.
ac <- function(x, k) sum((x[-(1:k)] - mean(x))*(x[1:(length(x) - k)] - mean(x)))/sum((x - mean(x))^2)
dw <- sum(diff(r)^2)/sum(r^2)
cat(sprintf("\nC3 residual lag-1 autocorrelation %.3f, lag-12 %.3f, Durbin-Watson %.4f, sd %.3f\n",
    ac(r, 1), ac(r, 12), dw, sd(r)))
# C4: Restquadratsumme mit Periode 75,8 Jahren gegenüber Periode = Index 59 (wie Alfs Skript).
cat(sprintf("C4 RSS with period 75.8: %.2f (sd %.3f); with period 59: %.2f (sd %.3f) [from 99a: res59/res758]\n",
    sum(ch$res758^2), sd(ch$res758), sum(ch$res59^2), sd(ch$res59)))
