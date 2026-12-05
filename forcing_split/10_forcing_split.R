# 10_forcing_split.R -- PREREG_forcing_split.md (+ Amendment 1, + Amendment 2 = Korrektur nach Pruefung). Arbeitsordner = forcing_split. Aufruf: Rscript 10_forcing_split.R
# Erster Lauf (vor der Korrektur) unveraendert in out_v1_2026-12-05/ samt 10_forcing_split_v1.R.
# Trend aus dem Antrieb (AR6) statt aus der Reihe: M0 Gerade, M1 Antrieb, M2 Antrieb + Sinus, M3 Richards, M4 Richards + Sinus.
suppressMessages({library(minpack.lm); library(purrr); library(tibble)})
source("R/funktionen_richards.R"); set.seed(2026)
rg <- read.csv("data/regional_monthly_ersst.csv"); gl <- read.csv("data/global_series.csv"); er <- read.csv("data/regional_monthly_ersst.csv")
ann <- function(df, col) { d <- aggregate(df[[col]], list(year = df$year), function(z) c(m = mean(z), n = sum(!is.na(z)))); d <- data.frame(year = d$year, y = d$x[, "m"], n = d$x[, "n"]); d[d$n == 12 & d$year <= 2019 & d$year >= 1850, c("year", "y")] }
Y <- list(y1 = ann(rg, "MED"), y2 = ann(gl, "ersst"))
AR6 <- read.csv("data/ar6_AR6_ERF_1750-2019.csv")
Fs <- list(F1 = AR6$co2, F2 = AR6$co2 + AR6$ch4 + AR6$n2o + AR6$other_wmghg, F3 = AR6$total); yrsF <- AR6$year
smooth <- function(F, tau) { if (tau == 0) return(F); a <- 1 - exp(-1/tau); x <- numeric(length(F)); x[1] <- F[1]; for (i in 2:length(F)) x[i] <- x[i-1] + a * (F[i] - x[i-1]); x }
gls <- function(X, y, it = 3) {
  n <- length(y); b <- solve(crossprod(X), crossprod(X, y)); r <- as.numeric(y - X %*% b); phi <- 0
  for (i in 1:it) { phi <- max(min(sum(r[-1] * r[-n]) / sum(r^2), .98), -.98)
    Xs <- rbind(X[1, ] * sqrt(1 - phi^2), X[-1, , drop = FALSE] - phi * X[-n, , drop = FALSE]); ys <- c(y[1] * sqrt(1 - phi^2), y[-1] - phi * y[-n])
    b <- solve(crossprod(Xs), crossprod(Xs, ys)); r <- as.numeric(y - X %*% b) }
  rss <- sum((ys - Xs %*% b)^2); list(b = as.numeric(b), phi = phi, rss = rss, aic = n * log(rss/n) - log(1 - phi^2) + 2 * (ncol(X) + 2), fit = as.numeric(X %*% b), n = n)
}
aic_nls <- function(r, p) { n <- length(r); phi <- max(min(sum(r[-1] * r[-n]) / sum(r^2), .98), -.98); rw <- c(r[1] * sqrt(1 - phi^2), r[-1] - phi * r[-n]); n * log(sum(rw^2)/n) - log(1 - phi^2) + 2 * (p + 2) }
xwin <- function(Fv, tau, yrs) smooth(Fv, tau)[match(yrs, yrsF)]
m1 <- function(y, yrs, Fv) { best <- NULL; for (tau in 0:60) { g <- gls(cbind(1, xwin(Fv, tau, yrs)), y); g$aic <- g$aic + 2; if (is.null(best) || g$aic < best$aic) { best <- g; best$tau <- tau } }; best }
scan_sin <- function(y, yrs, x, per = 40:120) { n <- length(y); X0 <- cbind(1, x); out <- matrix(NA, length(per), 4); colnames(out) <- c("per", "aic", "c1", "c2")
  for (j in seq_along(per)) { w <- 2 * pi / per[j]; g <- gls(cbind(X0, sin(w * yrs), cos(w * yrs)), y); out[j, ] <- c(per[j], g$aic + 2, g$b[3], g$b[4]) }  # + 2 = Periode (Amendment 2; vorher "+ 2 * 2" = tau + Periode, tau ist im Q1-Vergleich aber in M1 und M2 fest)
  out }
tlast <- function(c1, c2, per, end = 2019) { w <- 2 * pi / per; ts <- (atan2(c1, c2) / w) %% per; ts + per * floor((end - ts) / per) }
res_q1 <- list(); res_q2 <- list(); cat("== Q1/Q2 ==\n")
for (nm in c("y1", "y2")) for (fn in c("F1", "F2", "F3")) for (w0 in c(1850, 1880)) {
  d <- Y[[nm]]; d <- d[d$year >= w0, ]; y <- d$y; yrs <- d$year
  f1 <- m1(y, yrs, Fs[[fn]]); x <- xwin(Fs[[fn]], f1$tau, yrs)
  sc <- scan_sin(y, yrs, x); aic1 <- f1$aic - 2    # aic1 ohne tau-Zuschlag (tau ist in beiden Modellen fest)
  j <- which.min(sc[, "aic"]); dAIC <- aic1 - sc[j, "aic"]; Aamp <- sqrt(sc[j, "c1"]^2 + sc[j, "c2"]^2)
  # Amendment 1/2: beschreibendes dAIC mit tau auch in M2 neu gesucht (M1 und M2 zaehlen tau: f1$aic enthaelt +2, hier +2 dazu)
  bt <- c(aic = Inf, tau = NA, per = NA)
  for (tt in 0:60) { s2 <- scan_sin(y, yrs, xwin(Fs[[fn]], tt, yrs)); k <- which.min(s2[, "aic"]); if (s2[k, "aic"] + 2 < bt[["aic"]]) bt <- c(aic = unname(s2[k, "aic"]) + 2, tau = tt, per = unname(s2[k, "per"])) }
  dAIC_tau <- f1$aic - bt[["aic"]]
  p <- NA
  if (w0 == 1850) {
    n <- length(y); s <- sqrt(f1$rss / n); nd <- numeric(1000)
    for (b in 1:1000) { e <- numeric(n); e[1] <- rnorm(1, 0, s / sqrt(1 - f1$phi^2)); for (i in 2:n) e[i] <- f1$phi * e[i-1] + rnorm(1, 0, s)
      ys <- f1$fit + e; g1 <- gls(cbind(1, x), ys); sb <- scan_sin(ys, yrs, x); nd[b] <- g1$aic - min(sb[, "aic"]) }
    p <- mean(nd >= dAIC); null95 <- unname(quantile(nd, .95))
  } else null95 <- NA
  res_q1[[length(res_q1) + 1]] <- data.frame(series = nm, forcing = fn, from = w0, tau = f1$tau, beta = round(f1$b[2], 3), best_P = sc[j, "per"], dAIC = round(dAIC, 1), null95 = round(null95, 1), p = p, p_report = ifelse(is.na(p), "-", ifelse(p == 0, "<0.001", format(p))), amp_K = round(Aamp, 3), last_max = round(tlast(sc[j, "c1"], sc[j, "c2"], sc[j, "per"]), 1),
    dAIC_tau_research = round(dAIC_tau, 1), tau_research = bt[["tau"]], P_research = bt[["per"]])
  cat(sprintf("%s %s from %d: tau %d, best P %d, dAIC %.1f, p %s, amp %.3f K | tau re-searched: dAIC %.1f (tau %d, P %d)\n", nm, fn, w0, f1$tau, sc[j, "per"], dAIC,
      ifelse(is.na(p), "-", ifelse(p == 0, "<0.001", format(p))), Aamp, dAIC_tau, bt[["tau"]], bt[["per"]]))
}
Q1 <- do.call(rbind, res_q1); write.csv(Q1, "out/Q1_Q2_sinus.csv", row.names = FALSE)
# ---- Holm (PREREG Q1: ueber y1 und y2, Fall F2, Fenster 1850) und Urteile Q1/Q2 (Amendment 2)
h <- Q1[Q1$forcing == "F2" & Q1$from == 1850, c("series", "best_P", "dAIC", "p")]; h$p_used <- pmax(h$p, 1/1001); h$p_holm <- p.adjust(h$p_used, method = "holm")
cat("\nHolm (F2, 1850-2019; p = 0 als Schranke 1/1001):\n"); print(h, row.names = FALSE); write.csv(h, "out/Q1_Holm_F2.csv", row.names = FALSE)
q1ok <- function(fn) { r <- Q1[Q1$series == "y1" & Q1$forcing == fn & Q1$from == 1850, ]; r$best_P >= 65 & r$best_P <= 90 & r$p < 0.05 }
cat(sprintf("Q1-Urteil (y1, F1 UND F2: Periode 65-90 und p < 0.05): %s\n", ifelse(q1ok("F1") & q1ok("F2"), "Schwingung bleibt", "nicht erfuellt")))
a <- Q1$amp_K[Q1$series == "y1"]; lm_ <- Q1$last_max[Q1$series == "y1"]
cat(sprintf("Q2 (y1, 6 Kombinationen): Amplitude %.3f-%.3f K, (max-min)/max = %.0f %%, (max-min)/Mittel = %.0f %%; letztes Maximum %.1f-%.1f (Spanne %.1f Jahre)\n",
    min(a), max(a), 100 * (max(a) - min(a)) / max(a), 100 * (max(a) - min(a)) / mean(a), min(lm_), max(lm_), max(lm_) - min(lm_)))
cat(sprintf("Q2-Urteil: Amplitude %s (< 30 %%), Phase %s (< 15 Jahre) -> %s\n", ifelse((max(a) - min(a)) / max(a) < .3, "stabil", "nicht stabil"),
    ifelse(max(lm_) - min(lm_) < 15, "stabil", "nicht stabil"), ifelse((max(a) - min(a)) / max(a) < .3 & max(lm_) - min(lm_) < 15, "stabil", "nicht stabil")))
# ---- Q3a: Gleichgewichtswert bei konstantem Antrieb (M1, F2)
cat("\n== Q3a ==\n"); q3a <- list()
for (nm in c("y1", "y2")) { d <- Y[[nm]]; y <- d$y; yrs <- d$year; Fv <- Fs$F2; f1 <- m1(y, yrs, Fv)
  calc <- function(f, yy) { x <- smooth(Fv, f$tau); xb <- mean(x[yrsF %in% 1850:1900]); c(teq = f$b[2] * (Fv[length(Fv)] - xb), now = f$b[2] * (x[length(x)] - xb)) }
  est <- calc(f1, y); n <- length(y); s <- sqrt(f1$rss / n); bs <- matrix(NA, 2000, 2)
  for (b in 1:2000) { e <- numeric(n); e[1] <- rnorm(1, 0, s / sqrt(1 - f1$phi^2)); for (i in 2:n) e[i] <- f1$phi * e[i-1] + rnorm(1, 0, s)
    ys <- f1$fit + e; fb <- m1(ys, yrs, Fv); bs[b, ] <- calc(fb, ys) }
  q <- apply(bs, 2, quantile, c(.025, .975)); pipe <- bs[, 1] - bs[, 2]
  q3a[[nm]] <- data.frame(series = nm, tau = f1$tau, beta = round(f1$b[2], 3), T_eq = round(est[1], 2), T_eq_lo = round(q[1, 1], 2), T_eq_hi = round(q[2, 1], 2), now = round(est[2], 2), now_lo = round(q[1, 2], 2), now_hi = round(q[2, 2], 2), to_come = round(est[1] - est[2], 2), to_come_lo = round(quantile(pipe, .025), 2), to_come_hi = round(quantile(pipe, .975), 2))
  print(q3a[[nm]], row.names = FALSE) }
write.csv(do.call(rbind, q3a), "out/Q3a_Gleichgewicht.csv", row.names = FALSE)
# ---- M3/M4, Q3b
cat("\n== M3/M4 und Q3b (y1, Jahresreihe) ==\n")
d <- Y$y1; t <- d$year; y <- d$y; n <- length(y)
fl <- fit_logistisch(t, y); b_fest <- coef(fl)[["B"]]; fr <- fit_richards_b_fest(t, y, b_fest, coef(fl)); kr <- coef(fr)
aic3 <- aic_nls(resid(fr), 5); cat(sprintf("M3 frei: K %.2f (Schranke 8.0), nu %.2f, t0 %.0f, b %.3f, AIC %.1f\n", kr[["K"]], kr[["nu"]], kr[["t0"]], b_fest, aic3))
prof <- do.call(rbind, lapply(exp(seq(log(0.2), log(8), length.out = 25)), function(K) {
  f <- tryCatch(nlsLM(y ~ A + (K - A) / (1 + nu * exp(-b_fest * (t - t0)))^(1 / nu), data = data.frame(t = t, y = y, b_fest = b_fest, K = K), start = list(A = kr[["A"]], nu = kr[["nu"]], t0 = kr[["t0"]]),
      lower = c(A = -3, nu = 0.05, t0 = min(t)), upper = c(A = 1, nu = 10, t0 = max(t) + 50), control = anpassung_kontrolle()), error = function(e) NULL)
  data.frame(K = K, aic = if (is.null(f)) NA else aic_nls(resid(f), 4)) }))
prof$d <- prof$aic - min(c(prof$aic, aic3), na.rm = TRUE); ok <- prof$K[!is.na(prof$d) & prof$d < 2]
cat("K-Profil (K, dAIC):\n"); print(round(prof[, c("K", "d")], 2), row.names = FALSE)
Kbest <- if (aic3 <= min(prof$aic, na.rm = TRUE)) kr[["K"]] else prof$K[which.min(prof$aic)]
cat(sprintf("K mit dAIC < 2: %.2f bis %.2f (Faktor %.1f); bestes K %.2f; an der Schranke: %s\n", min(ok), max(ok), max(ok)/min(ok), Kbest, Kbest > 0.98 * 8 || Kbest < 1.02 * 0.2))
write.csv(prof, "out/Q3b_K_profil.csv", row.names = FALSE)
f4 <- scan_perioden(t, y, b_fest, kr, seq(50, 110, by = 2)); f4 <- f4[f4$konvergiert, ]; j <- which.min(f4$rss); P4 <- f4$periode_jahre[j]
fit4 <- fit_richards_harmonisch(t, y, b_fest, kr, P4); aic4 <- aic_nls(resid(fit4), 8)
# ---- Modellvergleich und Q4
cat("\n== Modellvergleich (AIC) und Vorhersage ==\n")
cmp <- list(); fc <- list()
for (nm in c("y1", "y2")) { d <- Y[[nm]]; y <- d$y; yrs <- d$year; g0 <- gls(cbind(1, yrs - mean(yrs)), y)
  row <- data.frame(series = nm, M0 = round(g0$aic, 1)); for (fn in c("F1", "F2", "F3")) row[[paste0("M1_", fn)]] <- round(m1(y, yrs, Fs[[fn]])$aic, 1)
  if (nm == "y1") { row$M3 <- round(aic3, 1); row$M4 <- round(aic4, 1); row$P_M4 <- P4 } else { flg <- fit_logistisch(yrs, y); b2 <- coef(flg)[["B"]]; fr2 <- tryCatch(fit_richards_b_fest(yrs, y, b2, coef(flg)), error = function(e) NULL); row$M3 <- if (is.null(fr2)) NA else round(aic_nls(resid(fr2), 5), 1); row$M4 <- NA; row$P_M4 <- NA }
  cmp[[nm]] <- row
  for (cut in c(1950, 1975, 2000)) { tr <- yrs <= cut; te <- yrs > cut & yrs <= min(cut + 20, 2019); mse <- c()
    lin <- lm(y[tr] ~ yrs[tr]); mse["M0"] <- mean((y[te] - (coef(lin)[1] + coef(lin)[2] * yrs[te]))^2)
    for (fn in c("F1", "F2", "F3")) { ft <- m1(y[tr], yrs[tr], Fs[[fn]]); xx <- xwin(Fs[[fn]], ft$tau, yrs); mse[paste0("M1_", fn)] <- mean((y[te] - (ft$b[1] + ft$b[2] * xx[te]))^2) }
    flt <- tryCatch(fit_logistisch(yrs[tr], y[tr]), error = function(e) NULL)
    m3 <- if (is.null(flt)) NULL else tryCatch(fit_richards_b_fest(yrs[tr], y[tr], coef(flt)[["B"]], coef(flt)), error = function(e) NULL)
    mse["M3"] <- if (is.null(m3)) NA else mean((y[te] - predict(m3, data.frame(t = yrs[te], b_fest = coef(flt)[["B"]])))^2)
    fc[[length(fc) + 1]] <- data.frame(series = nm, cutoff = cut, t(round(mse, 4))) } }
CMP <- do.call(rbind, lapply(cmp, function(r) { for (k in c("M3", "M4", "P_M4")) if (is.null(r[[k]])) r[[k]] <- NA; r })); print(CMP, row.names = FALSE); write.csv(CMP, "out/Modellvergleich_AIC.csv", row.names = FALSE)
FC <- do.call(rbind, fc); cat("\nMSE der Vorhersage (je 19-20 Jahre):\n"); print(FC, row.names = FALSE); write.csv(FC, "out/Q4_Vorhersage_MSE.csv", row.names = FALSE)
cat("\nQ4 Regel (M1_F2 < M0 und < M3 bei >= 2 von 3 Schnitten):\n")
for (nm in c("y1", "y2")) { z <- FC[FC$series == nm, ]
  cat(sprintf("%s: %d von 3 erfuellt; M3 nicht konvergiert (nicht entscheidbar, zaehlt als nicht erfuellt): %d; M1_F2 besser als Gerade M0: %d von 3\n", nm,
      sum(z$M1_F2 < z$M0 & z$M1_F2 < z$M3, na.rm = TRUE), sum(is.na(z$M3)), sum(z$M1_F2 < z$M0))) }
