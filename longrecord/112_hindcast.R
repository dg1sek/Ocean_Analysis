# 112_hindcast.R -- PREREG_hindcast.md. Run: Rscript 112_hindcast.R (from longrecord/)
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript longrecord/112_hindcast.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   ../harmonic_test/data/regional_monthly_ersst.csv
# Erzeugt: out/q13_log.txt; out/q13_results.rds
# Vorher auszuführen: nichts (läuft allein)
# ------------------------------------------------------------------------------------
# parallel: mehrere Kerne (NC = 6).
suppressMessages(library(parallel))
set.seed(2026, kind = "L'Ecuyer-CMRG")
NC <- 6
# Vier Nordatlantik-nahe Reihen (Mittelmeer, Golf von Mexiko, subpolar, subtropisch), Jahresmittel
# 1901-2019.
d <- read.csv(here::here("harmonic_test", "data", "regional_monthly_ersst.csv"))
S4 <- c("MED", "GOM", "NATL_SUBPOLAR", "NATL_SUBTROP")
A <- sapply(S4, function(nm) tapply(d[[nm]], d$year, mean, na.rm = TRUE))
yrs <- as.integer(rownames(A))
ok <- yrs >= 1901 & yrs <= 2019
A <- A[ok, ]
yrs <- yrs[ok]
N <- length(yrs)
Pg <- 60:100
# Stichjahre 1960, 1975, 1990: Es wird nur bis dahin gelernt und danach vorhergesagt
# (Hindcast-Test).
cuts <- c(1960, 1975, 1990)
# Trend (linear) plus Sinus mit Periode P anpassen.
sinfit <- function(y, t, P) {
  w <- 2*pi/P
  X <- cbind(1, t, cos(w*t), sin(w*t))
  co <- qr.solve(X, y)
  list(co = co, w = w, rss = sum((y - X %*% co)^2), P = P)
}
pred_sin <- function(f, t) f$co[1] + f$co[2]*t + f$co[3]*cos(f$w*t) + f$co[4]*sin(f$w*t)
# Ein Hindcast: Reihen normieren (Mittel und Streuung aus der Lernzeit), zu einem Signal mitteln
# (C). Fünf Modelle vergleichen: M0 Mittelwert, M1 linearer Trend, M2 Trend plus Sinus (beste
# Periode 60-100), M3 quadratischer Trend, M4 "Persistenz" (Mittel der letzten 10 Jahre).
hind <- function(Ymat, T0, detail = FALSE) {  # Ymat: N x 4 raw channels; returns skills (and details) for combined signal
  tr <- yrs <= T0
  te <- !tr
  Z <- sweep(sweep(Ymat, 2, colMeans(Ymat[tr, , drop = FALSE])), 2,
      apply(Ymat[tr, , drop = FALSE], 2, sd), "/")
  C <- rowMeans(Z)
  t <- yrs - mean(yrs[tr])
  ytr <- C[tr]
  ttr <- t[tr]
  tte <- t[te]
  yte <- C[te]
  m0 <- rep(mean(ytr), sum(te))
  co1 <- qr.solve(cbind(1, ttr), ytr)
  m1 <- co1[1] + co1[2]*tte
  co3 <- qr.solve(cbind(1, ttr, ttr^2), ytr)
  m3 <- co3[1] + co3[2]*tte + co3[3]*tte^2
  m4 <- rep(mean(tail(ytr, 10)), sum(te))
  fits <- lapply(Pg, function(P) sinfit(ytr, ttr, P))
  best <- fits[[which.min(sapply(fits, `[[`, "rss"))]]
  m2 <- pred_sin(best, tte)
  mse <- sapply(list(M0 = m0, M1 = m1, M2 = m2, M3 = m3, M4 = m4), function(m) mean((yte - m)^2))
  # Skill = 1 - MSE/MSE(M0). D = Skill von M2 minus der beste Skill der Modelle ohne Sinus. D über 0
  # heißt: der Sinus bringt Vorhersagewert.
  sk <- 1 - mse/mse["M0"]
  Dv <- sk["M2"] - max(sk[c("M1", "M3", "M4")])
  out <- list(skill = sk, D = unname(Dv), P = best$P)
  # Details: Bereich der Perioden, den der AIC zulässt (Profil), und Zeitpunkt des nächsten
  # vorhergesagten Maximums. Das wird mit dem beobachteten Maximum (11-Jahre-Mittel) verglichen.
  if (detail) {
    n <- length(ytr)
    rr <- sapply(fits, `[[`, "rss")
    gain <- n*log(sum(resid(lm(ytr ~ ttr))^2)/rr) - 4
    okP <- Pg[gain >= max(gain) - 3.84]
    nxt <- function(f) {
      tt <- seq(max(ttr) + 0.01, max(ttr) + 120, by = 0.1)
      v <- pred_sin(f, tt)
      i <- which(diff(sign(diff(v))) == -2) + 1
      if (length(i)) tt[i[1]] + mean(yrs[tr]) else NA
    }   # first local max after T0 (incl. trend)
    ymax <- sapply(okP, function(P) nxt(sinfit(ytr, ttr, P)))
    rm <- as.numeric(stats::filter(C, rep(1/11, 11), sides = 2))
    rmi <- which.max(replace(rm, is.na(rm) | !te, -Inf))
    out$detail <- list(P_best = best$P, P_interval = range(okP), max_pred_best = nxt(best),
        max_pred_range = range(ymax, na.rm = TRUE), obs_max_year = yrs[rmi],
        obs_at_edge = rmi >= max(which(!is.na(rm))) - 1)
  }
  out
}
# Ausgaben auch in q13_log.txt.
sink(here::here("longrecord", "out", "q13_log.txt"), split = TRUE)
cat("=== Hindcast of the combined signal (4 SST channels), T0 = 1960, 1975, 1990 ===\n")
# Hindcast für das kombinierte Signal und zum Vergleich für das Mittelmeer allein, bei allen drei
# Stichjahren.
res <- lapply(cuts, function(T0) hind(A, T0, TRUE))
resM <- lapply(cuts, function(T0) hind(A[, 1, drop = FALSE], T0))
for (i in seq_along(cuts)) {
  r <- res[[i]]
  cat(sprintf("\nT0 = %d: skill (1 - MSE/MSE0): M1 trend %.2f, M2 trend+sinus %.2f, M3 quadratic %.2f, M4 persistence %.2f;  D = %.2f;  M2 period chosen %d yr (profile interval %d-%d)\n",
      cuts[i], r$skill["M1"], r$skill["M2"], r$skill["M3"], r$skill["M4"], r$D, r$P,
      r$detail$P_interval[1], r$detail$P_interval[2]))
  cat(sprintf("   next maximum of the fitted curve: %.0f (over the profile interval of P: %.0f - %.0f); observed maximum of the 11-yr mean in the test years: %d%s\n",
      r$detail$max_pred_best, r$detail$max_pred_range[1], r$detail$max_pred_range[2],
      r$detail$obs_max_year, if (r$detail$obs_at_edge) " (at the edge of the data)" else ""))
  cat(sprintf("   single channel MED: skill M2 %.2f (combined %.2f), D %.2f\n", resM[[i]]$skill["M2"],
      r$skill["M2"], resM[[i]]$D))
}
Dbar <- mean(sapply(res, `[[`, "D"))
cat(sprintf("\nDbar = %.3f\n", Dbar))
# null: per-channel quadratic trend + VAR(1) noise
# Nullmodell: je Reihe quadratischer Trend plus VAR(1)-Rauschen (gekoppelt), ohne Schwingung.
tt <- yrs - mean(yrs)
Q <- apply(A, 2, function(y) {
  f <- lm(y ~ poly(tt, 2))
  list(mu = fitted(f), r = resid(f))
})
MU <- sapply(Q, `[[`, "mu")
RR <- sapply(Q, `[[`, "r")
fit <- ar(RR, order.max = 1, aic = FALSE, method = "ols", demean = TRUE)
Am <- fit$ar[1, , ]
Lc <- chol(fit$var.pred)
simv <- function() {
  e <- matrix(rnorm((N + 200)*4), ncol = 4) %*% Lc
  x <- matrix(0, N + 200, 4)
  for (i in 2:(N + 200)) x[i, ] <- Am %*% x[i - 1, ] + e[i, ]
  x[-(1:200), ]
}
# 1000 Zufallsreihen: mittleres D (Dbar) über die drei Stichjahre. p = Anteil mit mindestens so
# hohem Dbar wie in den Daten.
nul <- unlist(mclapply(1:1000, function(i) mean(sapply(cuts, function(T0) hind(MU + simv(), T0)$D)),
    mc.cores = NC))
p <- mean(nul >= Dbar)
cat(sprintf("Null (quadratic trend + VAR(1)): Dbar median %.3f, 95%% %.3f; p(Dbar >= data) = %.3f\n",
    median(nul), quantile(nul, .95), p))
sk2 <- sapply(res, function(r) r$skill["M2"])
Ds <- sapply(res, `[[`, "D")
# Entscheidung nach der Vorabregel: Sinus-Skill über 0 bei allen Stichjahren, D über 0 bei
# mindestens zwei, und p unter 0,05.
verdict <- all(sk2 > 0) && sum(Ds > 0) >= 2 && p < .05
cat(sprintf("\nDECISION: skill(M2) > 0 at all cut-offs: %s; D > 0 at %d of 3 cut-offs; p(Dbar) = %.3f -> predictive value beyond trends: %s\n",
    all(sk2 > 0), sum(Ds > 0), p, verdict))
sink()
saveRDS(list(res = res, resM = resM, nul = nul, p = p), here::here("longrecord", "out", "q13_results.rds"))
