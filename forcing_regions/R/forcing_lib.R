# forcing_lib.R -- Funktionen unveraendert aus ../forcing_split/10_forcing_split.R (Stand nach Amendment 2): smooth, gls, aic_nls, xwin, m1, scan_sin, tlast.
# xwin braucht die globale Variable yrsF (Jahre der Antriebsreihe).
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
