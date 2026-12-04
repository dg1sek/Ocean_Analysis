# 99a_alf_chain.R -- see PREREG_ssa_ml.md, part A. Run: Rscript 99a_alf_chain.R
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript harmonic_test/99a_alf_chain.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   data/regional_monthly_ersst.csv; data/solar/SN_d_tot_V2.0.csv (SILSO, selbst laden, siehe README)
# Erzeugt: out/alf_chain.rds; out/knots.rds; out/alf_chain_scan.csv
# Vorher auszuführen: nichts (läuft allein), muss aber VOR 99b bis 99g laufen
# ------------------------------------------------------------------------------------
# Schutzzeile: Die tägliche Sonnenfleckendatei von SILSO muss vorher in harmonic_test/data/solar
# liegen (Download siehe README).
for (f in c("data/solar/SN_d_tot_V2.0.csv")) if (!file.exists(here::here("harmonic_test", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "data/solar/SN_d_tot_V2.0.csv" = "SILSO-Sonnenflecken von sidc.be/SILSO laden (Datei SN_d_tot_V2.0.csv)"))
# Viele Pakete: Rssa (SSA), minpack.lm (nichtlineare Anpassung), splines, mgcv (GAM), MASS, zoo
# (Zeitreihen), itsmr (Saisonbereinigung). Alle wie in Alfs Skripten.
suppressMessages({
  library(Rssa)
  library(minpack.lm)
  library(splines)
  library(mgcv)
  library(MASS)
  library(zoo)
  library(itsmr)
})
# Fester Zufallsstart.
set.seed(2026)
# ---- A1 solar power as in Sun_power.R
# A1: Sonnenleistung wie in Alfs Skript Sun_power.R. Tägliche Sonnenflecken einlesen, negative Werte
# (= fehlt) entfernen.
sn <- read.csv2(here::here("harmonic_test", "data", "solar", "SN_d_tot_V2.0.csv"), header = FALSE,
    col.names = c("year","month","day","dec_date","SN","SN_err","N_obs","Nr_st"), dec = ".")
sn$SN[sn$SN < 0] <- NA
sn$dt.mnth <- sn$year + (sn$month - 1)/12
sn$dec.yr <- sn$dt.mnth + sn$day/365.25
d <- sn[!is.na(sn$SN) & sn$SN > 0, ]
# Auf ein Tagesraster interpolieren.
sp <- spline(x = d$dec.yr, y = d$SN, xout = seq(d$dec.yr[1], tail(d$dec.yr, 1), by = 1/365.24))
SP <- data.frame(dec.yr = sp$x, SP.intpl = pmax(sp$y, 0))
# Glatte Kurve (GAM mit negativer Binomialverteilung) durch die Sonnenflecken.
g <- mgcv::gam(SP.intpl ~ s(dec.yr, k = 60), data = SP, family = mgcv::negbin(1), scale = 1)
SP$fit <- exp(predict(g))
SP$dt.mnth <- as.numeric(as.yearmon(SP$dec.yr))
SPm <- aggregate(fit ~ dt.mnth, SP, mean)
# Umrechnung Sonnenflecken in Gesamtstrahlung (TSI) mit einem quadratischen Ansatz, Konstanten wie
# in Alfs Skript.
a <- 1365.66
b <- 0.0136
c2 <- -0.0000076
SPm$TSI <- 1000*(a + b*SPm$fit + c2*SPm$fit^2)/a
SPm$SI <- SPm$TSI - mean(SPm$TSI)
# Minima der Kurve = Knoten (Sonnenminima). Sie werden für Skript 99g gespeichert.
nodes <- which(diff(sign(diff(SPm$SI))) == 2) + 1
kn <- SPm$dt.mnth[nodes]
cat("solar minima (knots), n =", length(kn), ":", round(kn, 1), "\n")
saveRDS(kn, here::here("harmonic_test", "out", "knots.rds"))   # needed by 99g_resid_chain.R
# ---- MED anomaly as in Medi_anomaly.R
# Mittelmeer-Anomalien wie in Alfs Skript Medi_anomaly.R: Jahresgang (12 und 6 Monate) mit itsmr
# herausrechnen.
rg <- read.csv(here::here("harmonic_test", "data", "regional_monthly_ersst.csv"))
dt <- rg$year + (rg$month - 1)/12
Anom <- rg$MED
anom <- itsmr::Resid(Anom, c("season", 12, "season", 6))
dfm <- data.frame(dt.mnth = dt, anomaly = anom)
inb <- kn[kn > min(dt) & kn < max(dt)]
cat("knots inside 1850-2026:", length(inb), " outside dropped:", length(kn) - length(inb), "\n")
# "Solarer Trend": kubischer Spline durch die Daten mit Knoten an den Sonnenminima (wie in seinem
# Skript, alle Knoten).
fitb <- lm(anomaly ~ bs(dt.mnth, knots = kn, degree = 3), data = dfm)  # as in his script (all knots)
trend.solar <- as.numeric(predict(fitb))
# Fensterlänge für die SSA später: ein Drittel der Reihenlänge.
N <- length(trend.solar)
L <- floor(N/3)
cat("N =", N, " L =", L, "\n")
# ---- A2 logistic, Richards with B fixed, scan
t_vec <- dt
# A2: Anpassung der Trendkurve. Erst logistisch (Steilheit B), dann Richards-Kurve mit festem B,
# dann plus Sinus mit Periodenscan.
ctl <- nls.lm.control(maxiter = 500)
fit_log <- function(t, y) nlsLM(y ~ A + (K - A)/(1 + exp(-B*(t - t0))), data.frame(t = t, y = y),
    start = list(A = min(y), K = max(y) + .5, B = .1, t0 = median(t)), control = ctl)
fit_rf <- function(t, y, bf, il) nlsLM(y ~ A + (K - A)/(1 + nu*exp(-bf*(t - t0)))^(1/nu),
    data.frame(t = t, y = y), start = list(A = il[["A"]], K = il[["K"]],
        nu = 1, t0 = il[["t0"]]),
    lower = c(A = -3, K = .2, nu = .05, t0 = min(t)),
    upper = c(A = 1, K = 8, nu = 10, t0 = max(t) + 50), control = ctl)
fit_rh <- function(t, y, bf, ir, p) {
  w <- 2*pi/p
  nlsLM(y ~ A + (K - A)/(1 + nu*exp(-bf*(t - t0)))^(1/nu) + alpha*cw + beta*sw,
      data.frame(t = t, y = y, cw = cos(w*t), sw = sin(w*t)), start = list(A = ir[["A"]], K = ir[["K"]],
          nu = ir[["nu"]],
          t0 = ir[["t0"]],
          alpha = .02, beta = .02),
      lower = c(A = -3, K = .2, nu = .05, t0 = min(t), alpha = -2, beta = -2),
      upper = c(A = 1, K = 8, nu = 10, t0 = max(t) + 50, alpha = 2, beta = 2),
      control = nls.lm.control(maxiter = 500, ftol = 1e-8, ptol = 1e-8))
}
# Die Schritte nacheinander ausführen.
ml <- fit_log(t_vec, trend.solar)
pl <- coef(ml)
bfix <- pl[["B"]]
cat("logistic on trend.solar: ")
print(round(pl, 3))
mr <- fit_rf(t_vec, trend.solar, bfix, pl)
pr <- coef(mr)
cat("Richards (B fixed): ")
print(round(pr, 3))
# Periodenscan 70 bis 85 Jahre in Schritten von 0,1; für jede Periode eine Anpassung, gemerkt wird
# die Restquadratsumme.
p_grid <- seq(70, 85, by = .1)
sc <- do.call(rbind, lapply(p_grid,
    function(p) {
      m <- tryCatch(fit_rh(t_vec, trend.solar, bfix, pr, p), error = function(e) NULL)
      data.frame(period = p, rss = if (is.null(m)) NA else sum(resid(m)^2))
    }))
# Wichtig: In Alfs Skript wird die INDEX-Nummer des Minimums (z.B. 59) statt der zugehörigen Periode
# (75,8 Jahre) als Periode verwendet. Hier rechnen wir beides, um den Unterschied zu zeigen.
rss.min <- which.min(sc$rss)
cat("which.min(rss) =", rss.min, " -> p_grid[idx] =", p_grid[rss.min], "\n")
write.csv(sc, here::here("harmonic_test", "out", "alf_chain_scan.csv"), row.names = FALSE)
# m59 = Periode gleich Indexnummer (wie sein Skript); m758 = Periode gleich 75,8 Jahre (wie
# gemeint).
m59 <- fit_rh(t_vec, trend.solar, bfix, pr, rss.min)     # what his script does: p_val = rss.min (index!)
m758 <- fit_rh(t_vec, trend.solar, bfix, pr, p_grid[rss.min])
cat(sprintf("RSS with period = index (%d yr): %.4f   RSS with period = %.1f yr: %.4f\n", rss.min,
    sum(resid(m59)^2), p_grid[rss.min], sum(resid(m758)^2)))
cat("coef (period=index): ")
print(round(coef(m59), 3))
cat("coef (period=75.8): ")
print(round(coef(m758), 3))
# Ergebnisse speichern, damit andere Skripte (99b, 99e, 99g) sie benutzen.
saveRDS(list(t = t_vec, trend.solar = trend.solar, anomaly = anom, res59 = resid(m59),
    res758 = resid(m758), L = L, p_idx = rss.min, p_best = p_grid[rss.min]),
    here::here("harmonic_test", "out", "alf_chain.rds"))
# ---- A3 parestimate
# A3: parestimate (ESPRIT) liefert Perioden für Komponentengruppen. Hier auf die SSA des Trends und
# der beiden Restreihen angewendet, wie in seinem Skript.
s.trd <- ssa(trend.solar, L = L)
grp <- list(Trend.rsd = 1:2, Har.rsd2 = 3:7, Har.rsd3 = 4:6, Har.rsd4 = 8:9)
pe <- function(s, lab) {
  p <- parestimate(s, groups = grp, method = "esprit")
  cat("\nparestimate on", lab, "(months | years)\n")
  print(sapply(p, function(x) paste(round(x$periods, 1), collapse = " / ")))
  print(sapply(p, function(x) paste(round(x$periods/12, 1), collapse = " / ")))
}
pe(s.trd, "s.trd = SSA of trend.solar (what his residual script actually calls)")
for (nm in c("res59", "res758")) {
  r <- if (nm == "res59") resid(m59) else resid(m758)
  pe(ssa(r, L = L), paste("SSA of residuals", nm))
}
