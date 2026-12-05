# Task A: Q1 surrogate test for y1/F2/1850-2019 with more persistent noise nulls. Statistic = the script's own dAIC (PW-AR(1) GLS, tau fixed).
source("checks/setup.R")
L <- readRDS(file.path(OUT, "c1_fits.rds")); y <- L$y; yrs <- L$yrs; x <- L$x; f1 <- L$f1; n <- length(y)
obs <- stat_dAIC(y, yrs, x); cat("observed dAIC (script counting)", round(obs["d"], 2), "P", obs["per"], "\n")
# invariance check: statistic does not depend on a, beta of the null mean
e0 <- rnorm(n); cat("invariance check:", round(stat_dAIC(e0, yrs, x)["d"] - stat_dAIC(e0 + 3 - 2 * x, yrs, x)["d"], 10), "\n")
# noise models on M1 residuals (H0) and on M2 residuals (H1, P fixed at best)
w <- 2 * pi / obs[["per"]]; S <- cbind(sin(w * yrs), cos(w * yrs))
r1 <- L$r
g2 <- gls(cbind(1, x, S), y); r2 <- y - g2$fit
fitn <- function(r) list(ar1 = arima(r, c(1,0,0), include.mean = FALSE, method = "ML"), ar2 = arima(r, c(2,0,0), include.mean = FALSE, method = "ML"),
                         arma11 = arima(r, c(1,0,1), include.mean = FALSE, method = "ML"))
N1 <- fitn(r1); N2 <- fitn(r2)
for (h in c("H0 (M1 resid)", "H1 (M2 resid)")) { N <- if (h == "H0 (M1 resid)") N1 else N2
  cat(h, ": AIC AR1", round(AIC(N$ar1), 2), " AR2", round(AIC(N$ar2), 2), " ARMA11", round(AIC(N$arma11), 2), " | ARMA11 coef", round(coef(N$arma11), 3), " sigma", round(sqrt(N$arma11$sigma2), 4), "\n") }
# joint ML with sinusoid in the regression (is AR(1) adequate once the sinusoid is in?)
for (o in list(c(1,0,0), c(2,0,0), c(1,0,1))) { fj <- arima(y, order = o, xreg = cbind(x, S), method = "ML"); fj0 <- arima(y, order = o, xreg = x, method = "ML")
  cat(sprintf("joint ML order (%s): AIC M1 %.2f, M2(P=%d) %.2f -> dAIC (sin/cos only, +period => -2) %.2f\n", paste(o, collapse=","), AIC(fj0), obs[["per"]], AIC(fj), AIC(fj0) - AIC(fj) - 2)) }
# ARFIMA(0,d,0) by exact Gaussian likelihood (Cholesky) on residuals
acvf_fd <- function(d, n) { rho <- cumprod(c(1, ((1:(n-1)) - 1 + d) / ((1:(n-1)) - d))); g0 <- gamma(1 - 2*d) / gamma(1 - d)^2; g0 * rho }
nll_fd <- function(d, r) { n <- length(r); G <- toeplitz(acvf_fd(d, n)); R <- chol(G); z <- backsolve(R, r, transpose = TRUE); s2 <- sum(z^2)/n; n*log(s2) + 2*sum(log(diag(R))) }
fdfit <- function(r) { o <- optimize(nll_fd, c(-0.45, 0.49), r = r); n <- length(r); d <- o$minimum; G <- toeplitz(acvf_fd(d, n)); R <- chol(G); z <- backsolve(R, r, transpose = TRUE)
  list(d = d, s2 = sum(z^2)/n, aic = o$objective + n*log(2*pi) + n + 2*2) }
FD1 <- fdfit(r1); FD2 <- fdfit(r2)
cat(sprintf("ARFIMA(0,d,0) exact ML: H0 d %.3f AIC %.2f | H1 d %.3f AIC %.2f\n", FD1$d, FD1$aic, FD2$d, FD2$aic))
# simulators
sim_arma <- function(f, n, burn = 500) { cf <- coef(f); ar <- cf[grep("^ar", names(cf))]; ma <- cf[grep("^ma", names(cf))]
  as.numeric(arima.sim(list(ar = ar, ma = ma), n = n, n.start = burn, sd = sqrt(f$sigma2))) }
sim_fd <- function(F, n) { R <- chol(toeplitz(acvf_fd(F$d, n)) * F$s2); as.numeric(crossprod(R, rnorm(n))) }
run_null <- function(gen, B, seed) { set.seed(seed); nd <- numeric(B); pp <- numeric(B); for (b in 1:B) { s <- stat_dAIC(gen(), yrs, x); nd[b] <- s["d"]; pp[b] <- s["per"] }
  c(B = B, n_ge = sum(nd >= obs[["d"]]), p = (sum(nd >= obs[["d"]]) + 1) / (B + 1), q95 = unname(quantile(nd, .95)), q99 = unname(quantile(nd, .99)), max = max(nd), share_P65_90 = mean(pp >= 65 & pp <= 90)) }
B <- 500; t0 <- Sys.time()
res <- rbind(
  AR1_H0    = run_null(function() { e <- numeric(n); s <- sqrt(f1$rss/n); e[1] <- rnorm(1, 0, s/sqrt(1 - f1$phi^2)); for (i in 2:n) e[i] <- f1$phi*e[i-1] + rnorm(1, 0, s); e }, B, 101),
  AR2_H0    = run_null(function() sim_arma(N1$ar2, n), B, 102),
  ARMA11_H0 = run_null(function() sim_arma(N1$arma11, n), B, 103),
  ARFIMA_H0 = run_null(function() sim_fd(FD1, n), B, 104),
  ARMA11_H1 = run_null(function() sim_arma(N2$arma11, n), B, 105),
  ARFIMA_H1 = run_null(function() sim_fd(FD2, n), B, 106))
print(round(res, 4)); cat("time (s):", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "\n")
cat("note: p = (#null >= obs + 1)/(B + 1); observed dAIC", round(obs[["d"]], 2), "(script counting; consistent counting adds +2 to both, p unchanged)\n")
write.csv(data.frame(null = rownames(res), res), file.path(OUT, "c2_noise_null_y1F2.csv"), row.names = FALSE)
saveRDS(list(N1 = N1, N2 = N2, FD1 = FD1, FD2 = FD2), file.path(OUT, "c2_noise_models.rds"))
