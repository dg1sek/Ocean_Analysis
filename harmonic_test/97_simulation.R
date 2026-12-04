# 97_simulation.R -- coupled stochastic oscillators (PREREG_sim.md). Run: Rscript 97_simulation.R
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript harmonic_test/97_simulation.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   data/regional_monthly_ersst.csv; R/alf_tools.R
# Erzeugt: out/sim_results.csv; out/sim_real_med.csv
# Vorher auszuführen: nichts (läuft allein)
# ------------------------------------------------------------------------------------
# parallel: mehrere Prozessorkerne. RNGkind: Zufallsgenerator, der in parallelen Läufen unabhängige
# Ströme liefert.
suppressMessages(library(parallel))
source(here::here("harmonic_test", "R", "alf_tools.R"))
RNGkind("L'Ecuyer-CMRG")
set.seed(2026)
# Jahre 1850-2025, Perioden 60-100 für den Scan. Es folgt die echte Mittelmeerreihe (MED), um die
# Simulation im Aufbau an sie anzulehnen.
t <- 1850:2025
n <- length(t)
per <- 60:100
rg <- read.csv(here::here("harmonic_test", "data", "regional_monthly_ersst.csv"))
rg <- rg[rg$year <= 2025, ]
ymed <- as.numeric(tapply(rg$MED, rg$year, mean))
# Quadratischer Trend der echten Reihe und die Streuung der Reste (sd_res). Die simulierten Reihen
# bekommen denselben Trend und dieselbe Streuung.
X0 <- cbind(1, (t - 1988)/100, ((t - 1988)/100)^2)
f0 <- lm.fit(X0, ymed)
trend <- as.numeric(X0 %*% f0$coefficients)
sd_res <- sd(f0$residuals)
cat(sprintf("real MED: residual sd about the quadratic = %.3f K\n", sd_res))
# Simuliert einen "stochastischen Oszillator": Rauschen, das durch einen schwach gedämpften
# Schwinger läuft. P = Periode, Q = Güte (je größer, desto regelmäßiger). Es entsteht eine
# unregelmäßige Schwingung ohne feste Phase.
ar2sim <- function(P, Q, n) {
  w <- 2*pi/P
  r <- exp(-w/(2*Q))
  x <- as.numeric(stats::filter(rnorm(n + 300), c(2*r*cos(w), -r^2), method = "recursive"))[-(1:300)]
  x/sd(x)
}
# Zieht eine zufällige Periode zwischen 10 und 150 Jahren. Im Szenario S1a ist der Bereich 55-110
# Jahre ausgenommen (es gibt dann keine echte 80-Jahre-Schwingung).
draw_period <- function(scen) {
  repeat {
    p <- exp(runif(1, log(10), log(150)))
    if (scen != "S1a" || p < 55 || p > 110) return(p)
  }
}
# Vier Szenarien: S0 = nur Trend plus Rauschen; S1a = drei Oszillatoren, keiner bei 55-110 Jahren;
# S1b = drei Oszillatoren mit zufälligen Perioden; S2 = einer davon bei 65-85 Jahren.
make_series <- function(scen) {
  if (scen == "S0") {
    e <- as.numeric(stats::filter(rnorm(n + 100), 0.3, method = "recursive"))[-(1:100)]
    return(trend + sd_res*e/sd(e))
  }
  Ps <- replicate(3, draw_period(scen))
  if (scen == "S2") Ps[1] <- runif(1, 65, 85)
  Qs <- runif(3, 2, 10)
  f <- runif(1, .3, .7)
  osc <- rowSums(sapply(1:3, function(k) ar2sim(Ps[k], Qs[k], n)))/sqrt(3)
  bg <- as.numeric(stats::filter(rnorm(n + 100), 0.3, method = "recursive"))[-(1:100)]
  bg <- bg/sd(bg)
  trend + sd_res*(sqrt(f)*osc/sd(osc) + sqrt(1 - f)*bg)
}
# Bester Sinus (Periode, AIC-Gewinn) einer Reihe.
scanb <- function(y) {
  s <- sin_scan(y, t, per, 2)
  j <- which.max(s$dAIC)
  c(P = s$period[j], g = s$dAIC[j])
}
# Rauschtest wie bei den echten Daten: Zufallsreihen aus Trend plus AR(1)- oder AR(2)-Rauschen,
# jeweils bester AIC-Gewinn.
null_max <- function(y, kind, nsim = 100) {
  f <- lm.fit(X0, y)
  r <- f$residuals
  mu <- as.numeric(X0 %*% f$coefficients)
  if (kind == "AR1") {
    ph <- sum(r[-1]*r[-n])/sum(r^2)
    sdi <- sd(r)*sqrt(1 - ph^2)
    gen <- function() as.numeric(stats::filter(rnorm(n + 100, 0, sdi), ph, method = "recursive"))[-(1:100)]
  }
  else {
    a <- ar(r, order.max = 2, aic = FALSE, method = "yule-walker")
    gen <- function() as.numeric(stats::filter(rnorm(n + 100, 0, sqrt(a$var.pred)), a$ar,
        method = "recursive"))[-(1:100)]
  }
  vapply(1:nsim, function(i) scanb(mu + gen())[["g"]], 0)
}
design <- function(tt, P = NULL) {
  x <- (tt - 1988)/100
  cbind(1, x, x^2, if (!is.null(P)) cbind(sin(2*pi*tt/P), cos(2*pi*tt/P)))
}
# Vorhersage-Skill (siehe Skript 70) für die Stichjahre 1950, 1975, 2000.
skills <- function(y) sapply(c(1950, 1975, 2000), function(Y) {
  tr <- t <= Y
  s <- sin_scan(y[tr], t[tr], per, 2)
  P <- s$period[which.max(s$dAIC)]
  c0 <- lm.fit(design(t[tr]), y[tr])$coefficients
  c1 <- lm.fit(design(t[tr], P), y[tr])$coefficients
  yf <- y[!tr]
  1 - sum((yf - design(t[!tr], P) %*% c1)^2)/sum((yf - design(t[!tr]) %*% c0)^2)
})
# Schwellen, die die echte Mittelmeerreihe beim Skill erreicht hat.
thr <- c(0.53, 0.50, 0.39)
# Eine simulierte Reihe durch die ganze Prüfkette schicken: Scan, p-Werte gegen AR(1) und AR(2),
# Vorhersagetest.
one <- function(scen) {
  y <- make_series(scen)
  o <- scanb(y)
  p1 <- mean(null_max(y, "AR1") >= o[["g"]])
  p2 <- mean(null_max(y, "AR2") >= o[["g"]])
  sk <- skills(y)
  c(P = o[["P"]], gain = o[["g"]], p_ar1 = p1, p_ar2 = p2, pass_fc = as.numeric(sum(sk > thr) >= 2),
      sk1 = sk[1], sk2 = sk[2], sk3 = sk[3])
}
# 400 simulierte Reihen je Szenario (parallel auf 8 Kernen). Gezählt wird, wie oft die Prüfkette
# eine Schwingung bei 60-90 Jahren meldet (p unter 0,05). Bei S0 und S1a ist das die Rate falscher
# Alarme.
NS <- 400
res <- list()
for (scen in c("S0", "S1a", "S1b", "S2")) {
  m <- do.call(rbind,
      mclapply(1:NS, function(i) one(scen), mc.cores = 8))
  m <- as.data.frame(m)
  m$scen <- scen
  res[[scen]] <- m
  fl1 <- m$P >= 60 & m$P <= 90 & m$p_ar1 < .05
  fl2 <- m$P >= 60 & m$P <= 90 & m$p_ar2 < .05
  cat(sprintf("%-4s n = %d | flagged (60-90 yr, p<0.05): AR(1) null %.1f %%, AR(2) null %.1f %% | median AIC gain %.1f (90th pct %.1f) | forecast rule passes %.1f %%\n",
      scen, NS, 100*mean(fl1), 100*mean(fl2), median(m$gain), quantile(m$gain, .9), 100*mean(m$pass_fc)))
}
R <- do.call(rbind, res)
write.csv(R, here::here("harmonic_test", "out", "sim_results.csv"), row.names = FALSE)
# real Mediterranean series
# Zum Vergleich dieselbe Prüfung an der echten Mittelmeerreihe.
o <- scanb(ymed)
pa1 <- mean(null_max(ymed, "AR1", 300) >= o[["g"]])
pa2 <- mean(null_max(ymed, "AR2", 300) >= o[["g"]])
cat(sprintf("\nreal MED (1850-2025): best period %d yr, AIC gain %.1f; p (AR(1) null) = %.3f, p (AR(2) null) = %.3f\n",
    o[["P"]],
    o[["g"]],
    pa1, pa2))
write.csv(data.frame(P = o[["P"]], gain = o[["g"]], p_ar1 = pa1, p_ar2 = pa2),
    here::here("harmonic_test", "out", "sim_real_med.csv"), row.names = FALSE)
