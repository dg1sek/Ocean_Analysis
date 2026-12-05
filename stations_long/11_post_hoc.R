# 11_post_hoc.R -- NACHTRAEGLICH (nicht in der Vorabfestlegung): Gegenprobe zum CET-Ergebnis in D2. Kein Teil der Regeln.
source("R/alf_tools.R"); set.seed(2026)
e02 <- readRDS("../ocean_basins_clean/out/02_richards_harmonisch.rds"); P0 <- e02$beste_periode; w0 <- 2*pi/P0
tstar <- (atan2(e02$koeffizienten[["beta"]], e02$koeffizienten[["alpha"]]) / w0) %% P0
R <- read.csv("out/10_composite_R.csv"); C <- read.csv("out/10_CET_annual.csv")
cat("SD der Jahreswerte: R", round(sd(R$y), 3), "degC, CET", round(sd(C$y), 3), "degC\n")
fixed_c <- function(y, t, quad = 1) {
  n <- length(y); tt <- (t - mean(t)) / (diff(range(t)) / 2); Xt <- cbind(1, poly(tt, quad, raw = TRUE))
  r0 <- resid(lm.fit(Xt, y)); phi <- sum(r0[-1] * r0[-n]) / sum(r0^2)
  pw <- function(M) rbind(M[1, , drop = FALSE] * sqrt(1 - phi^2), M[-1, , drop = FALSE] - phi * M[-n, , drop = FALSE])
  f <- lm.fit(cbind(pw(Xt), pw(cbind(cos(2*pi*(t - tstar)/P0)))), pw(matrix(y)))
  f$coefficients[ncol(Xt) + 1]
}
d2 <- function(D, quad = 1, nsim = 3000) {
  y <- (D$y - mean(D$y))/sd(D$y); t <- D$year; n <- length(y); tt <- (t - mean(t))/(diff(range(t))/2)
  Xt <- cbind(1, poly(tt, quad, raw = TRUE)); fit <- lm.fit(Xt, y); r <- resid(fit); phi <- sum(r[-1]*r[-n])/sum(r^2); sdi <- sd(r)*sqrt(1 - phi^2)
  obs <- fixed_c(y, t, quad); nc <- numeric(nsim)
  for (i in 1:nsim) nc[i] <- abs(fixed_c(y - r + as.numeric(stats::filter(rnorm(n + 100, 0, sdi), phi, method = "recursive"))[-(1:100)], t, quad))
  data.frame(n = n, from = min(t), to = max(t), trend = ifelse(quad == 1, "linear", "quadratic"), c_sd = round(obs, 3), p = mean(nc >= abs(obs)))
}
cat("\nCET 1659-2026, linear:   "); print(d2(C), row.names = FALSE)
cat("CET 1659-2026, quadratisch (Trend mit Kruemmung):\n"); print(d2(C, 2), row.names = FALSE)
cat("CET nur 1744-2026, linear:\n"); print(d2(C[C$year >= 1744, ]), row.names = FALSE)
cat("CET nur 1744-2026, quadratisch:\n"); print(d2(C[C$year >= 1744, ], 2), row.names = FALSE)
cat("Komposit R 1744-2026, quadratisch:\n"); print(d2(R, 2), row.names = FALSE)
