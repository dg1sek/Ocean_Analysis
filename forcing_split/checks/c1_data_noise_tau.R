source("checks/setup.R")
suppressMessages(library(fracdiff))
cat("== D: data handling ==\n")
for (nm in c("y1","y2")) { d <- Y[[nm]]; cat(nm, "n", nrow(d), "years", range(d$year), "missing years in 1850-2019:", setdiff(1850:2019, d$year), "\n") }
mm <- aggregate(rg$MED, list(year = rg$year), function(z) sum(!is.na(z))); cat("MED months/yr table (1850-2019):\n"); print(table(mm$x[mm$year <= 2019]))
dup <- sum(duplicated(rg[, c("year","month")])); cat("duplicated year-month rows in regional:", dup, "; in global:", sum(duplicated(gl[, c("year","month")])), "\n")
cat("AR6 years contiguous:", all(diff(yrsF) == 1), range(yrsF), "\n")
# smooth(): check vs explicit convolution
tau <- 32; a <- 1 - exp(-1/tau); Fv <- Fs$F2; xs <- smooth(Fv, tau)
k <- a * (1 - a)^(0:(length(Fv)-1)); xc <- sapply(seq_along(Fv), function(i) sum(k[1:i] * Fv[i:1])) + (1 - a)^(seq_along(Fv)) * 0
cat("smooth() vs explicit exp-kernel convolution (max abs diff, F2, tau 32):", signif(max(abs(xs[-1] - xc[-1])), 3), " (x[1]=F[1]=", Fv[1], ")\n")
cat("kernel weights sum to 1 (equilibrium gain 1):", round(sum(k), 4), "\n")

cat("\n== A: noise models, y1 / F2 / 1850-2019 ==\n")
d <- Y$y1; y <- d$y; yrs <- d$year
f1 <- m1(y, yrs, Fs$F2); x <- xwin(Fs$F2, f1$tau, yrs)
cat("M1: tau", f1$tau, "beta", round(f1$b[2], 4), "phi(PW)", round(f1$phi, 3), "\n")
# Joint ML: regression on x with different error models (same y, same regressors -> AIC comparable)
fits <- list(
  AR1    = arima(y, order = c(1,0,0), xreg = x, method = "ML"),
  AR2    = arima(y, order = c(2,0,0), xreg = x, method = "ML"),
  ARMA11 = arima(y, order = c(1,0,1), xreg = x, method = "ML"),
  AR3    = arima(y, order = c(3,0,0), xreg = x, method = "ML"),
  ARMA21 = arima(y, order = c(2,0,1), xreg = x, method = "ML"))
for (nm in names(fits)) { f <- fits[[nm]]; cat(sprintf("%-7s AIC %.2f  coefs: %s\n", nm, AIC(f), paste(names(coef(f)), round(coef(f), 3), collapse = " "))) }
# ARFIMA on M1 residuals (fracdiff): compare with AR(1) on the same residuals (exact Gaussian lik. via arima)
r <- y - (f1$b[1] + f1$b[2] * x)
a1r <- arima(r, order = c(1,0,0), include.mean = FALSE, method = "ML")
a2r <- arima(r, order = c(2,0,0), include.mean = FALSE, method = "ML")
amr <- arima(r, order = c(1,0,1), include.mean = FALSE, method = "ML")
fd0 <- fracdiff(r, nar = 0, nma = 0); fd1 <- fracdiff(r, nar = 1, nma = 0)
cat(sprintf("\nOn M1 residuals: AR1 AIC %.2f (phi %.3f) | AR2 AIC %.2f (%s) | ARMA11 AIC %.2f (%s)\n", AIC(a1r), coef(a1r)[1], AIC(a2r), paste(round(coef(a2r),3), collapse=","), AIC(amr), paste(round(coef(amr),3), collapse=",")))
# fracdiff log.likelihood is for the mean-removed series; AIC = -2LL + 2*(k+1)
cat(sprintf("ARFIMA(0,d,0): d %.3f AIC %.2f | ARFIMA(1,d,0): d %.3f phi %.3f AIC %.2f\n", fd0$d, -2*fd0$log.likelihood + 2*2, fd1$d, fd1$ar, -2*fd1$log.likelihood + 2*3))
cat("Ljung-Box on AR(1)-whitened residuals (lags 5,10,20):", round(sapply(c(5,10,20), function(L) Box.test(resid(a1r), L, "Ljung-Box", fitdf = 1)$p.value), 3), "\n")
cat("ACF of M1 residuals lags 1-10:", round(acf(r, 10, plot = FALSE)$acf[2:11], 2), "\n")
ar1acf <- coef(a1r)[1]^(1:10); cat("AR(1) implied ACF        :", round(ar1acf, 2), "\n")
saveRDS(list(f1 = f1, x = x, y = y, yrs = yrs, fits = fits, a1r = a1r, a2r = a2r, amr = amr, fd0 = fd0, fd1 = fd1, r = r), file.path(OUT, "c1_fits.rds"))

cat("\n== C: tau profile, y1 / F2 / 1850-2019 (M1 and M2 with P=74) ==\n")
w <- 2*pi/74
pr <- t(sapply(0:60, function(tau) { xx <- xwin(Fs$F2, tau, yrs); g <- gls(cbind(1, xx), y); g2 <- gls(cbind(1, xx, sin(w*yrs), cos(w*yrs)), y)
  sb <- scan_sin(y, yrs, xx); c(tau = tau, aicM1 = g$aic, beta = g$b[2], phi = g$phi, aicM2_74 = g2$aic, aicM2best = min(sb[, "aic"]) - 4, perM2best = unname(sb[which.min(sb[, "aic"]), "per"])) }))
pr <- as.data.frame(pr); pr$dM1 <- pr$aicM1 - min(pr$aicM1); pr$dM2 <- pr$aicM2best - min(pr$aicM2best)
print(round(pr[pr$tau %in% c(0,1,2,5,8,10,15,20,25,30,32,35,40,45,50,55,60), c("tau","dM1","beta","phi","dM2","perM2best")], 3), row.names = FALSE)
cat("M1 tau min:", pr$tau[which.min(pr$aicM1)], " set dM1<2:", range(pr$tau[pr$dM1 < 2]), " local minima M1:", pr$tau[which(diff(sign(diff(pr$aicM1))) == 2) + 1], "\n")
cat("M2 (best P) tau min:", pr$tau[which.min(pr$aicM2best)], " set dM2<2:", range(pr$tau[pr$dM2 < 2]), "\n")
# Amendment 1 description: observed dAIC with tau re-searched in M2 (tau counted in both)
aicM1_tau <- min(pr$aicM1) + 2; aicM2_tau <- min(pr$aicM2best) + 2 + 2 + 0  # +2 tau, +2 period (sin/cos already in ncol)
cat(sprintf("dAIC with tau re-searched in both (tau and period counted): %.2f  (M2 best tau %d, P %d)\n", aicM1_tau - aicM2_tau, pr$tau[which.min(pr$aicM2best)], pr$perM2best[which.min(pr$aicM2best)]))
write.csv(pr, file.path(OUT, "c1_tau_profile_y1F2.csv"), row.names = FALSE)
