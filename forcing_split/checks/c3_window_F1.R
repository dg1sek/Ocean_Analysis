# Task A (more draws, F1 too) and Task B (1880-2019 window p-values), y1. Statistic = script's dAIC; tau fixed at the window's own M1 estimate.
source("checks/setup.R")
sim_ar1 <- function(f1, n) { e <- numeric(n); s <- sqrt(f1$rss/n); e[1] <- rnorm(1, 0, s/sqrt(1 - f1$phi^2)); for (i in 2:n) e[i] <- f1$phi*e[i-1] + rnorm(1, 0, s); e }
sim_arma <- function(f, n, burn = 500) { cf <- coef(f); as.numeric(arima.sim(list(ar = cf[grep("^ar", names(cf))], ma = cf[grep("^ma", names(cf))]), n = n, n.start = burn, sd = sqrt(f$sigma2))) }
one <- function(fn, w0, B_ar1, B_arma, seed) {
  d <- Y$y1; d <- d[d$year >= w0, ]; y <- d$y; yrs <- d$year; n <- length(y)
  f1 <- m1(y, yrs, Fs[[fn]]); x <- xwin(Fs[[fn]], f1$tau, yrs); obs <- stat_dAIC(y, yrs, x)
  r <- y - f1$fit; a1 <- arima(r, c(1,0,0), include.mean = FALSE, method = "ML"); am <- arima(r, c(1,0,1), include.mean = FALSE, method = "ML")
  set.seed(seed); nd1 <- replicate(B_ar1, stat_dAIC(f1$fit + sim_ar1(f1, n), yrs, x)[["d"]])
  set.seed(seed + 1); nd2 <- replicate(B_arma, stat_dAIC(sim_arma(am, n), yrs, x)[["d"]])
  data.frame(series = "y1", forcing = fn, from = w0, n = n, tau = f1$tau, phi = round(f1$phi, 3), best_P = obs[["per"]], dAIC_script = round(obs[["d"]], 2), dAIC_consistent = round(obs[["d"]] + 2, 2),
    dAIC_resid_AR1_vs_ARMA11 = round(AIC(a1) - AIC(am), 2), arma11 = paste(round(coef(am), 3), collapse = "/"),
    B_ar1 = B_ar1, ge_ar1 = sum(nd1 >= obs[["d"]]), p_ar1 = round((sum(nd1 >= obs[["d"]]) + 1)/(B_ar1 + 1), 4), q95_ar1 = round(quantile(nd1, .95), 2),
    B_arma = B_arma, ge_arma = sum(nd2 >= obs[["d"]]), p_arma11 = round((sum(nd2 >= obs[["d"]]) + 1)/(B_arma + 1), 4), q95_arma11 = round(quantile(nd2, .95), 2), row.names = NULL)
}
t0 <- Sys.time()
res <- rbind(one("F2", 1850, 500, 2000, 201), one("F1", 1850, 500, 1000, 301), one("F2", 1880, 1000, 1000, 401), one("F1", 1880, 1000, 1000, 501))
print(res, row.names = FALSE); cat("time (s):", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "\n")
write.csv(res, file.path(OUT, "c3_window_F1_pvalues.csv"), row.names = FALSE)
# Holm over y1, y2 for F2 under the ARMA(1,1) null for y1 (y2 p from the script, 0.322)
p1 <- res$p_arma11[res$forcing == "F2" & res$from == 1850]; cat("Holm (y1 ARMA11-null p, y2 script p 0.322):", round(p.adjust(c(p1, 0.322), "holm"), 4), "\n")
