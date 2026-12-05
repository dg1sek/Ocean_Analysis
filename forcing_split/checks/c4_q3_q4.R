# Task C/D: T_eq dependence on tau, Q3a bootstrap tau=0 share (spot check), Q4 details (M3 bounds, M1 bias), Q2 spread without F3.
source("checks/setup.R")
cat("== T_eq / now / to_come vs fixed tau (M1, F2, 1850-2019) ==\n")
for (nm in c("y1", "y2")) { d <- Y[[nm]]; y <- d$y; yrs <- d$year; Fv <- Fs$F2
  tab <- t(sapply(c(0, 4, 10, 20, 32, 45, 60), function(tau) { g <- gls(cbind(1, xwin(Fv, tau, yrs)), y); xs <- smooth(Fv, tau); xb <- mean(xs[yrsF %in% 1850:1900])
    c(tau = tau, dAIC = g$aic, beta = g$b[2], T_eq = g$b[2] * (Fv[length(Fv)] - xb), now = g$b[2] * (xs[length(xs)] - xb)) }))
  tab <- as.data.frame(tab); tab$dAIC <- tab$dAIC - min(tab$dAIC); tab$to_come <- tab$T_eq - tab$now; cat(nm, "\n"); print(round(tab, 3), row.names = FALSE) }
cat("\n== Q3a bootstrap spot check (400 draws, seed 9), share tau=0 and tau=60 ==\n")
set.seed(9)
for (nm in c("y1", "y2")) { d <- Y[[nm]]; y <- d$y; yrs <- d$year; Fv <- Fs$F2; f1 <- m1(y, yrs, Fv); n <- length(y); s <- sqrt(f1$rss/n)
  tb <- replicate(400, { e <- numeric(n); e[1] <- rnorm(1, 0, s/sqrt(1 - f1$phi^2)); for (i in 2:n) e[i] <- f1$phi*e[i-1] + rnorm(1, 0, s); m1(f1$fit + e, yrs, Fv)$tau })
  cat(nm, "true tau", f1$tau, "| share tau=0:", mean(tb == 0), " tau=60:", mean(tb == 60), " quantiles 5/25/50/75/95:", quantile(tb, c(.05, .25, .5, .75, .95)), "\n") }
cat("\n== Q4 details ==\n")
for (nm in c("y1", "y2")) { d <- Y[[nm]]; y <- d$y; yrs <- d$year
  for (cut in c(1950, 1975, 2000)) { tr <- yrs <= cut; te <- yrs > cut & yrs <= min(cut + 20, 2019)
    ft <- m1(y[tr], yrs[tr], Fs$F2); xx <- xwin(Fs$F2, ft$tau, yrs); pr1 <- ft$b[1] + ft$b[2]*xx[te]
    lin <- lm(y[tr] ~ yrs[tr]); pr0 <- coef(lin)[1] + coef(lin)[2]*yrs[te]
    flt <- tryCatch(fit_logistisch(yrs[tr], y[tr]), error = function(e) e)
    m3 <- if (inherits(flt, "error")) flt else tryCatch(fit_richards_b_fest(yrs[tr], y[tr], coef(flt)[["B"]], coef(flt)), error = function(e) e)
    m3txt <- if (inherits(m3, "error")) paste("M3 FAILED:", if (inherits(flt, "error")) "logistic" else "richards", "-", substr(conditionMessage(m3), 1, 60)) else { k <- coef(m3); pr3 <- predict(m3, data.frame(t = yrs[te], b_fest = coef(flt)[["B"]]))
      sprintf("M3 K %.3f nu %.2f t0 %.0f b %.3f, mean pred %.3f, MSE %.4f", k[["K"]], k[["nu"]], k[["t0"]], coef(flt)[["B"]], mean(pr3), mean((y[te] - pr3)^2)) }
    cat(sprintf("%s cut %d: obs mean %.3f | M0 pred %.3f | M1F2 tau %d phi %.2f pred %.3f bias %.3f MSE %.4f | %s\n", nm, cut, mean(y[te]), mean(pr0), ft$tau, ft$phi, mean(pr1), mean(y[te] - pr1), mean((y[te] - pr1)^2), m3txt)) } }
cat("\n== Q2: amplitude spread y1 ==\n"); q <- read.csv("out/Q1_Q2_sinus.csv"); q <- q[q$series == "y1", ]
sp <- function(a) c(rel_range_to_max = (max(a) - min(a))/max(a), max_over_min = max(a)/min(a)); cat("all six:", round(sp(q$amp_K), 3), " years", range(q$last_max), "\n"); cat("without F3:", round(sp(q$amp_K[q$forcing != "F3"]), 3), " years", range(q$last_max[q$forcing != "F3"]), "\n")
cat("\n== Q3b: M3 free fit vs data ==\n"); d <- Y$y1; t <- d$year; y <- d$y; fl <- fit_logistisch(t, y); fr <- fit_richards_b_fest(t, y, coef(fl)[["B"]], coef(fl))
cat("data mean 2010-2019", round(mean(y[t >= 2010]), 3), " max", round(max(y), 3), " fit at 2019", round(predict(fr, data.frame(t = 2019, b_fest = coef(fl)[["B"]])), 3), " K", round(coef(fr)[["K"]], 3), "\n")
