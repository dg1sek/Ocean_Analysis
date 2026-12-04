# A2_run.R : main analysis, parallel over records
# ---- Reihenfolge und Dateien (Stand 2026-12-04) ----------------------------------------
# Start: Rscript coral_test/A2_run.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt),
#        oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here
#        (oder .Rproj); das Paket 'here' muss installiert sein.
# Liest:   out/records.rds; A2_lib.R
# Erzeugt: out/hale.rds; out/results.rds
# Vorher auszuführen: A2_load.R
# ------------------------------------------------------------------------------------
# Schutzzeile: Die Reihen müssen vorher mit A2_load.R eingelesen worden sein.
for (f in c("out/records.rds")) if (!file.exists(here::here("coral_test", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "out/records.rds" = "zuerst A2_load.R ausführen"))
base <- paste0(here::here("coral_test"), "/")   # Ordner coral_test; der Arbeitsordner ist egal (Paket here)
wd <- base
source(paste0(wd, "A2_lib.R"))
dat <- readRDS(paste0(wd, "out/records.rds"))
R <- dat$R
# Hale-Reihe (Sonnenflecken mit wechselndem Vorzeichen) aus den Sonnenflecken bauen und speichern.
hale <- build_hale(dat$sun)
saveRDS(hale, paste0(wd, "out/hale.rds"))
cat("Hale cycle minima:", round(hale$minima, 1), "\n")
# Anzahl der Zufallsreihen je Messreihe: NSURR für das Spektrum, NSTAT für die Phasen-Statistik,
# NDATE für die Datierungsfehler-Probe.
NSURR <- 2000
NSTAT <- 1000
NDATE <- 200
# Alles für EINE Messreihe. Wird später für alle Reihen parallel auf mehreren Prozessen ausgeführt.
process <- function(r, hale, seed) {
  set.seed(seed)
  df <- r$df
  yrs <- min(df$year):max(df$year)
  # Lücken in der Jahresreihe linear auffüllen (ngap = Anzahl der aufgefüllten Jahre).
  x <- approx(df$year, df$x, xout = yrs)$y
  ngap <- length(yrs) - nrow(df)
  N <- length(x)
  # Vorbehandlung: Langsames abziehen, normieren (siehe A2_lib.R).
  xs <- pretreat(x, yrs)
  # --- spectrum
  # Spektrum der echten Reihe; im Band 15 bis 25 Jahre den höchsten Gipfel (pk) merken.
  pg <- pgram(xs)
  band <- pg$f >= 1 / 25 & pg$f <= 1 / 15
  jb <- which(band)[which.max(pg$p[band])]
  pk <- 1 / pg$f[jb]
  # Rauschmodell der Reihe schätzen (einmal für die Rohreihe, einmal für die vorbehandelte).
  fit <- ar1_fit(x - mean(x))
  fit2 <- ar1_fit(xs)
  nf <- length(pg$f)
  SP <- matrix(NA, NSURR, nf)
  smax <- numeric(NSURR)
  smax2 <- numeric(NSURR)
  SS <- vector("list", NSTAT)
  # Hauptschleife: 2000 Zufallsreihen mit demselben Rauschen erzeugen, gleich vorbehandeln und deren
  # Spektrum merken.
  # Für die ersten 1000 zusätzlich die Phasen-Kennzahlen (stat_all). So entsteht die
  # Vergleichsverteilung "Was kommt ohne echtes Signal heraus?".
  for (i in 1:NSURR) {
    s <- ar1_sim(N, fit)
    ss <- pretreat(s, yrs)
    q <- pgram(ss)$p
    SP[i, ] <- q
    smax[i] <- max(q[band])
    if (i <= NSTAT) SS[[i]] <- stat_all(ss, yrs, hale)
    s2 <- ar1_sim(N, fit2)
    s2 <- (s2 - mean(s2)) / sd(s2)
    smax2[i] <- max(pgram(s2)$p[band])
  }
  # 95-%-Schwelle des Rauschens je Frequenz; p_band = Anteil der Zufallsreihen, deren bester Gipfel
  # im Band mindestens so hoch ist wie der echte.
  q95 <- apply(SP, 2, quantile, 0.95)
  qmean <- colMeans(SP)
  spec <- list(f = pg$f, p = pg$p, q95 = q95, qmean = qmean, peakP = pk, peakpow = pg$p[jb],
      pct_point = mean(SP[, jb] < pg$p[jb]), p_band = (1 + sum(smax >= max(pg$p[band]))) / (1 + NSURR),
      p_band_filtfit = (1 + sum(smax2 >= max(pg$p[band]))) / (1 + NSURR), phi = fit$phi, phi_filt = fit2$phi)
  # --- stationarity / phase
  # Phasen-Kennzahlen der echten Reihe, p-Werte gegen die Zufallsreihen (pv).
  ob <- stat_all(xs, yrs, hale)
  pv <- function(o, s) if (is.na(o)) NA else (1 + sum(s >= o, na.rm = TRUE)) / (1 + sum(!is.na(s)))
  sR <- function(nm) sapply(SS, function(z) z[[nm]])
  pvals <- c(RN = pv(ob$RN, sR("RN")), RS = pv(ob$RS, sR("RS")), RH = pv(ob$RH, sR("RH")),
      maxr = pv(ob$maxr, sR("maxr")))
  thr <- c(RN = quantile(sR("RN"), .95, na.rm = TRUE), RS = quantile(sR("RS"), .95, na.rm = TRUE),
      RH = quantile(sR("RH"), .95, na.rm = TRUE))
  # surrogate window-period spread (sd of best period) for comparison
  # Wie stabil ist die beste Periode zwischen den 100-Jahre-Fenstern? Verglichen mit den
  # Zufallsreihen (kleine Streuung = stabil).
  spS <- sapply(SS, function(z) sd(z$bestP))
  spO <- sd(ob$bestP)
  pstab <- (1 + sum(spS <= spO)) / (1 + NSTAT)            # small sd = stable
  # --- dating error
  # Datierungsfehler: Korallen-Jahreszahlen sind unsicher. Hier wird die Zeitachse 200-mal zufällig
  # verzerrt (Fehler wächst in die Vergangenheit, 0,1 Jahre je Schritt) und alles neu gerechnet.
  dstat <- NULL
  if (NDATE > 0) {
    dstat <- lapply(1:NDATE, function(i) {
      # Die erste Zeile unten ist ein Überbleibsel ("placeholder") und wird sofort von der zweiten
      # überschrieben.
      w <- cumsum(c(0, rnorm(N - 1, 0, 0.1)))[N:1][N:1]   # placeholder, overwritten below
      w <- rev(cumsum(c(0, rnorm(N - 1, 0, 0.1))))        # error 0 at youngest (last) year, grows toward past
      tn <- yrs + w
      xx <- approx(tn, x, xout = yrs)$y
      xx[is.na(xx)] <- x[is.na(xx)]
      xs2 <- pretreat(xx, yrs)
      z <- stat_all(xs2, yrs, hale)
      c(RN = z$RN, RS = z$RS, RH = z$RH, phN = z$fullN[["ph"]], phS = z$fullS[["ph"]], phH = z$fullH[["ph"]],
          ampN = z$fullN[["amp"]], ampS = z$fullS[["amp"]], bpsd = z$bpsd, maxr = z$maxr)
    })
    dstat <- do.call(rbind, dstat)
  }
  list(name = r$name, N = N, ngap = ngap, yrs = range(yrs), x = x, xs = xs, spec = spec, obs = ob,
      pvals = pvals, thr = thr,
      pstab = pstab, spO = spO, spSmed = median(spS), dstat = dstat,
      surr_full = t(sapply(SS, function(z) c(N = z$fullN[["ph"]], S = z$fullS[["ph"]], H = z$fullH[["ph"]]))))
}
# Parallelrechnung: bis zu 7 Prozesse, jeder lädt A2_lib.R. wd0 ist der Ordner coral_test (here),
# damit auch die Prozesse die Datei finden.
library(parallel)
cl <- makeCluster(min(7, detectCores() - 1))
wd0 <- normalizePath(here::here("coral_test"))
clusterExport(cl, c("hale", "NSURR", "NSTAT", "NDATE", "process", "wd0"))
clusterEvalQ(cl, {
  source(file.path(wd0, "A2_lib.R"))
  NULL
})
# Je Reihe ein eigener Zufallsstart (Seed), damit die Ergebnisse jedes Mal gleich sind.
seeds <- 2026 + seq_along(R)
t0 <- Sys.time()
# Alle Reihen verteilen und rechnen lassen (dynamisch: freier Prozess nimmt die nächste Reihe).
res <- clusterMap(cl, function(r, s) process(r, hale, s), R, seeds, SIMPLIFY = FALSE, .scheduling = "dynamic")
stopCluster(cl)
cat("elapsed", format(Sys.time() - t0), "\n")
names(res) <- names(R)
# Ergebnisse in out/results.rds speichern. A2_post.R wertet sie aus.
saveRDS(res, paste0(wd, "out/results.rds"))
