# 98_ssa_residuals.R -- see PREREG_ssa_resid.md. Run: Rscript 98_ssa_residuals.R
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript harmonic_test/98_ssa_residuals.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   data/regional_monthly_ersst.csv
# Erzeugt: out/ssa_resid_mcssa.csv; out/ssa_resid_fig.png
# Vorher auszuführen: nichts (läuft allein)
# ------------------------------------------------------------------------------------
# Rssa: SSA. minpack.lm: nichtlineare Anpassung.
suppressMessages(library(Rssa))
suppressMessages(library(minpack.lm))
set.seed(2026)
rg <- read.csv(here::here("harmonic_test", "data", "regional_monthly_ersst.csv"))
# Monatsreihe des Mittelmeers (nicht Jahresmittel), N Monate.
t <- rg$t
y <- rg$MED
N <- length(y)
cat(sprintf("monthly MED anomaly %.2f-%.2f, n = %d\n", min(t), max(t), N))
# Feste Periode des Sinus aus unserem Nachbau von Alfs Kette (75,8 Jahre).
P <- 75.8
w <- 2*pi/P
d <- data.frame(t = t, y = y)
ctl <- nls.lm.control(maxiter = 500, ftol = 1e-10, ptol = 1e-10)
tf <- function(...) tryCatch(suppressWarnings(nlsLM(...)), error = function(e) NULL)
# Schritt 1: logistische Kurve für die Steilheit B (S-förmiger Trend).
m1 <- tf(y ~ A + (K - A)/(1 + exp(-B*(t - t0))), d,
    start = list(A = min(y), K = max(y) + .5, B = .1, t0 = 2000),
    lower = c(A = -3, K = .2, B = 0, t0 = 1850), upper = c(A = 1, K = 50, B = 2, t0 = 2200),
    control = ctl)
stopifnot(!is.null(m1))
d$Bc <- coef(m1)[["B"]]
d$cw <- cos(w*t)
d$sw <- sin(w*t)
# Schritt 2: Richards-Kurve plus Sinus mit fester Periode, mehrere Startwerte; die beste Anpassung
# gewinnt.
best <- NULL
for (nu0 in c(.3, .6, 1.5, 3)) for (k0 in c(2, 4,
    8)) {
      m <- tf(y ~ A + (K - A)/(1 + nu*exp(-Bc*(t - t0)))^(1/nu) + alpha*cw + beta*sw,
          d, start = list(A = coef(m1)[["A"]], K = k0, nu = nu0, t0 = coef(m1)[["t0"]],
              alpha = .02, beta = .02),
          lower = c(A = -3, K = .2, nu = .05, t0 = 1850, alpha = -2, beta = -2),
          upper = c(A = 1, K = 50, nu = 10, t0 = 2200, alpha = 2, beta = 2), control = ctl)
      if (!is.null(m) && (is.null(best) || sum(resid(m)^2) < sum(resid(best)^2))) best <- m
    }
stopifnot(!is.null(best))
cat("Richards + 75.8-yr harmonic (monthly): ")
print(round(coef(best), 3))
# Reste (Residuen) nach Abzug von Trend und Sinus. Die Frage: Steckt in ihnen noch eine Schwingung?
r <- resid(best)
cat(sprintf("residual sd = %.3f K\n", sd(r)))
# SSA der Reste mit Fensterlänge N/3 (in Monaten).
L <- floor(N/3)
s <- ssa(r, L = L)
cat(sprintf("window L = %d months = %.1f yr\n", L, L/12))
# Gruppen von Komponenten wie in Alfs Skript: Trend (1-2) und drei Varianten der "Harmonischen"
# (3-7, 4-6, 8-9).
groups <- list(Trend.rsd = 1:2, Har.rsd2 = 3:7, Har.rsd3 = 4:6, Har.rsd4 = 8:9)
# ESPRIT: schätzt für jede Gruppe die Perioden (Jahre).
pe <- parestimate(s, groups = groups, method = "esprit")
per_months <- sapply(pe, function(x) {
  pp <- try(x$periods, silent = TRUE)
  if (inherits(pp, "try-error")) NA else paste(round(pp/12, 1), collapse = "/")
})
cat("\nparestimate on the SSA of the RESIDUALS (periods in years; negative or Inf = no oscillation):\n")
print(per_months)
# Dominante Periode jedes Eigenvektors per Fourier-Gipfel und der Anteil an der Varianz.
U <- s$U[, 1:10]
fp <- function(v) {
  f <- Mod(fft(c(v - mean(v), rep(0, 4*length(v)))))^2
  k <- which.max(f[2:(length(f) %/% 2)])
  length(c(v, rep(0, 4*length(v))))/k/12
}
cat("dominant period of each eigenvector (years, Fourier peak): ")
cat(round(apply(U, 2, fp), 1), "\n")
cat("share of variance (%): ")
cat(round(100*s$sigma[1:10]^2/sum(s$sigma^2), 1), "\n")
# MC-SSA
# MC-SSA (Monte-Carlo-SSA): Wie groß dürfen die Eigenwerte bei reinem AR(1)-Rauschen werden? Dazu
# Kovarianzmatrix der Reste und 300 Zufallsreihen.
lagcov <- function(x) {
  x <- x - mean(x)
  a <- acf(x, lag.max = L - 1, type = "covariance", plot = FALSE)$acf[, 1, 1]
  toeplitz(a)
}
Cd <- lagcov(r)
eg <- eigen(Cd, symmetric = TRUE)
Ue <- eg$vectors[, 1:12]
lam <- eg$values[1:12]
ph <- sum(r[-1]*r[-N])/sum(r^2)
sdi <- sd(r)*sqrt(1 - ph^2)
NS <- 300
sur <- t(replicate(NS, {
  e <- as.numeric(stats::filter(rnorm(N + 200, 0, sdi), ph,
      method = "recursive"))[-(1:200)]
  Cs <- lagcov(e)
  colSums(Ue * (Cs %*% Ue))
}))
# 95-%-Schwelle je Komponente; "above_95" = TRUE heißt, die Komponente liegt über dem Rauschen.
hi <- apply(sur, 2, quantile, .95)
tab <- data.frame(k = 1:12, share_pct = round(100*lam/sum(eg$values), 1),
    period_yr = round(apply(Ue, 2, fp), 1), eigenvalue = round(lam, 4), surrogate95 = round(hi, 4),
    above_95 = lam > hi)
cat(sprintf("\nMC-SSA against AR(1) (phi = %.2f), 300 surrogates; eigenvalue of the data vs 95th percentile of the surrogate variance in the same eigen-direction:\n", ph))
print(tab, row.names = FALSE)
write.csv(tab, here::here("harmonic_test", "out", "ssa_resid_mcssa.csv"), row.names = FALSE)
# Abbildung: die Gruppen als Kurven (Rekonstruktion).
rc <- reconstruct(s, groups = groups)
png(here::here("harmonic_test", "out", "ssa_resid_fig.png"), 2000, 900, res = 200)
par(mar = c(4, 4, 2, 1))
matplot(t, cbind(rc$Trend.rsd, rc$Har.rsd2, rc$Har.rsd3, rc$Har.rsd4), type = "l", lty = 1,
    lwd = 1.5, col = c("#d62728", "#2ca02c", "#1f77b4", "#9467bd"), xlab = "Jahr",
    ylab = "Residuum (K)", main = "SSA der Residuen nach Richards + 75,8-Jahre-Sinus (unser Nachbau)")
legend("topleft", names(groups), col = c("#d62728", "#2ca02c", "#1f77b4", "#9467bd"), lwd = 2,
    horiz = TRUE, bty = "n", cex = .7)
dev.off()
