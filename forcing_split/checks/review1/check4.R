# Reviewer check 4: (a) Q3a bootstrap with an independent seed, tau=0 share; (b) Q1 null for y1 F2 1850 with an independent seed
setwd(".")  # Arbeitsordner = forcing_split
src <- readLines("10_forcing_split.R")
eval(parse(text = src[3:24]))
set.seed(7)
t0 <- Sys.time()
for (nm in c("y1","y2")) { d <- Y[[nm]]; y <- d$y; yrs <- d$year; Fv <- Fs$F2; f1 <- m1(y, yrs, Fv)
  calc <- function(f) { x <- smooth(Fv, f$tau); xb <- mean(x[yrsF %in% 1850:1900]); c(teq = f$b[2] * (Fv[length(Fv)] - xb), now = f$b[2] * (x[length(x)] - xb)) }
  est <- calc(f1); n <- length(y); s <- sqrt(f1$rss / n); B <- 2000; bs <- matrix(NA, B, 3); colnames(bs) <- c("teq","now","tau")
  for (b in 1:B) { e <- numeric(n); e[1] <- rnorm(1, 0, s / sqrt(1 - f1$phi^2)); for (i in 2:n) e[i] <- f1$phi * e[i-1] + rnorm(1, 0, s)
    ys <- f1$fit + e; fb <- m1(ys, yrs, Fv); cc <- calc(fb); bs[b, ] <- c(cc, fb$tau) }
  pipe <- bs[,1] - bs[,2]
  cat(nm, "est teq", round(est[1],2), "now", round(est[2],2), "to_come", round(est[1]-est[2],2), "\n")
  cat("  teq 2.5/97.5:", round(quantile(bs[,1], c(.025,.975)),2), " now:", round(quantile(bs[,2], c(.025,.975)),2), " to_come:", round(quantile(pipe, c(.025,.975)),3), "\n")
  cat("  share tau=0:", mean(bs[,3]==0), " share to_come==0 exactly:", mean(abs(pipe) < 1e-12), " tau quantiles 5/50/95:", quantile(bs[,3], c(.05,.5,.95)), "\n")
  cat("  share to_come < 0:", mean(pipe < 0), "\n")
}
cat("Q3a time (s):", round(as.numeric(difftime(Sys.time(), t0, units="secs")),1), "\n")
# Q1 null, y1 F2 1850, independent seed, 1000 draws (tau fixed at M1 estimate)
set.seed(11)
d <- Y$y1; d <- d[d$year >= 1850,]; y <- d$y; yrs <- d$year; Fv <- Fs$F2
f1 <- m1(y, yrs, Fv); x <- xwin(Fv, f1$tau, yrs); sc <- scan_sin(y, yrs, x); aic1 <- f1$aic - 2
dAIC_obs <- aic1 - min(sc[,"aic"])
n <- length(y); s <- sqrt(f1$rss/n); nd <- numeric(1000); t1 <- Sys.time()
for (b in 1:1000) { e <- numeric(n); e[1] <- rnorm(1, 0, s/sqrt(1-f1$phi^2)); for (i in 2:n) e[i] <- f1$phi*e[i-1] + rnorm(1, 0, s)
  ys <- f1$fit + e; g1 <- gls(cbind(1, x), ys); sb <- scan_sin(ys, yrs, x); nd[b] <- g1$aic - min(sb[,"aic"]) }
cat("Q1 y1 F2 1850: observed dAIC (script counting)", round(dAIC_obs,2), " null max", round(max(nd),2), " null 95%", round(quantile(nd,.95),2), " #null>=obs", sum(nd >= dAIC_obs), "of 1000\n")
cat("Q1 null time (s):", round(as.numeric(difftime(Sys.time(), t1, units="secs")),1), "\n")
cat("Q1 observed dAIC with consistent counting (+2):", round(dAIC_obs + 2, 2), "\n")
