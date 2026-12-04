# 111_multichannel.R -- PREREG_multichannel.md. Run: Rscript 111_multichannel.R (from longrecord/)
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript longrecord/111_multichannel.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   ../harmonic_test/data/regional_monthly_ersst.csv; ../sahara/out/q9_results.rds; data/amon.us.long.data
# Erzeugt: out/q12_log.txt; out/q12_results.rds
# Vorher auszuführen: sahara/107_sahel_oscillation.R
# ------------------------------------------------------------------------------------
# 111: Zeigen mehrere unabhängige Reihen bei etwa 76 Jahren dieselbe Phase? Schutzzeile: Skript q9
# aus sahara (Ergebnisdatei q9_results.rds) muss vorher gelaufen sein.
for (f in c("../sahara/out/q9_results.rds")) if (!file.exists(here::here("longrecord", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "../sahara/out/q9_results.rds" = "zuerst sahara/107_sahel_oscillation.R ausführen"))
# parallel: mehrere Kerne (NC = 6).
suppressMessages(library(parallel))
set.seed(2026, kind = "L'Ecuyer-CMRG")
NC <- 6
# Jahresmittel der Regionsreihen. S4 = vier Nordatlantik-nahe Reihen (Mittelmeer, Golf von Mexiko,
# subpolarer und subtropischer Nordatlantik); CT = drei Kontrollreihen (Westpazifik, Nordpazifik,
# Nino3.4).
d <- read.csv(here::here("harmonic_test", "data", "regional_monthly_ersst.csv"))
ann <- function(nm) tapply(d[[nm]], d$year, mean, na.rm = TRUE)
S4 <- c("MED", "GOM", "NATL_SUBPOLAR", "NATL_SUBTROP")
CT <- c("WPWP", "NPAC", "NINO34")
A <- sapply(c(S4, CT), ann)
yrs <- as.integer(rownames(A))
# Zusätzlich die Sahel-Regenreihe aus dem sahara-Ordner und die gemessene AMO (NOAA PSL).
q9 <- readRDS(here::here("sahara", "out", "q9_results.rds"))
sah <- setNames(q9$R, q9$yg)
am <- read.table(here::here("longrecord", "data", "amon.us.long.data"), skip = 1, nrows = 168, fill = TRUE)
am[am == -99.99] <- NA
amo <- setNames(rowMeans(am[, 2:13], na.rm = TRUE), am[, 1])
Pg <- 60:100
# Phasor: Sinus und Kosinus der Periode P anpassen und als komplexe Zahl zurückgeben. Betrag =
# Amplitude, Winkel = Phase.
phasor <- function(y, t, P, quad = FALSE) {
  w <- 2*pi/P
  X <- cbind(1, t, if (quad) t^2, cos(w*t), sin(w*t))
  co <- qr.solve(X, y)
  k <- ncol(X)
  complex(real = co[k - 1], imaginary = -co[k])
}
mat_ph <- function(Y, t, P, quad) apply(Y, 2, function(y) phasor(y, t, P, quad))
# R4: Wie gut stimmen die Phasen der vier Reihen überein? Mittel der Einheitsvektoren; 1 = alle
# Phasen gleich, nahe 0 = verstreut.
R4 <- function(Y, t, P, quad) {
  z <- mat_ph(Y, t, P, quad)
  Mod(mean(z/Mod(z)))
}
# G: wie R4, aber mit Amplituden gewichtet (Amplitude geteilt durch Streuung der Reihe).
Gg <- function(Y, t, P, quad) {
  z <- mat_ph(Y, t, P, quad)/apply(Y, 2, sd)
  Mod(sum(z))/sum(Mod(z))
}
circmean <- function(z) Arg(mean(z/Mod(z)))
# Phasenunterschied, auf +/- 180 Grad gebracht.
dphi <- function(a, b) ((Arg(a) - Arg(b) + pi) %% (2*pi)) - pi
# Eine Analyse für ein Zeitfenster y0-y1 und einen Trend (linear oder quadratisch).
run <- function(y0, y1, quad, label) {
  cat(sprintf("\n==================== window %d-%d, %s detrending ====================\n", y0, y1,
      if (quad) "quadratic" else "linear"))
  ok <- yrs >= y0 & yrs <= y1
  t <- yrs[ok] - mean(yrs[ok])
  Y <- A[ok, S4]
  N <- nrow(Y)
  # R4 und G für alle Perioden 60-100; Maximum, Periode des Maximums und Wert bei 75,8.
  Rp <- sapply(Pg, function(P) R4(Y, t, P, quad))
  Gp <- sapply(Pg, function(P) Gg(Y, t, P, quad))
  S <- max(Rp)
  Pm <- Pg[which.max(Rp)]
  i758 <- 75.8
  R758 <- R4(Y, t, i758, quad)
  G758 <- Gg(Y, t, i758, quad)
  cat(sprintf("R4 at 75.8 = %.2f, G at 75.8 = %.2f;  max R4 = %.2f at P = %d yr (G there %.2f); mean R4 over 60-100 = %.2f\n",
      R758, G758, S, Pm, Gp[which.max(Rp)], mean(Rp)))
  # detrend for the VAR fit
  # Rauschmodell: VAR(1) (jede Reihe hängt vom Vorjahr aller Reihen ab) aus den Resten. Damit werden
  # Zufallsreihen mit der gleichen Kopplung erzeugt, aber ohne gemeinsame Schwingung.
  Yd <- apply(Y, 2, function(y) resid(lm(y ~ poly(t, if (quad) 2 else 1))))
  fit <- ar(Yd, order.max = 1, aic = FALSE, method = "ols", demean = TRUE)
  Am <- fit$ar[1, , ]
  Sg <- fit$var.pred
  Lc <- chol(Sg + diag(1e-12, ncol(Sg)))
  simv <- function() {
    e <- matrix(rnorm((N + 200)*ncol(Yd)), ncol = ncol(Yd)) %*% Lc
    x <- matrix(0, N + 200, ncol(Yd))
    for (i in 2:(N + 200)) x[i, ] <- Am %*% x[i - 1, ] + e[i, ]
    x[-(1:200), ]
  }
  # 2000 Zufallsreihen: Maximum von R4 über 60-100 Jahre und R4 bei 75,8. p = Anteil der
  # Zufallsreihen mit mindestens so hohem Wert.
  sims <- mclapply(1:2000, function(i) {
    Z <- simv()
    r <- sapply(Pg, function(P) R4(Z, t, P, quad))
    c(max(r), R4(Z, t, i758, quad))
  }, mc.cores = NC)
  sm <- do.call(rbind, sims)
  p_max <- mean(sm[, 1] >= S)
  p_758 <- mean(sm[, 2] >= R758)
  cat(sprintf("VAR(1) null: p(max R4 over 60-100) = %.3f (null median %.2f, 95%% %.2f); p(R4 at 75.8) = %.3f (null median %.2f)\n",
      p_max, median(sm[, 1]), quantile(sm[, 1], .95), p_758, median(sm[, 2])))
  # Phasen und Amplituden der einzelnen Reihen bei 75,8 Jahren und bei der besten Periode; dazu
  # Sahel-Regen, AMO und die Kontrollreihen. Phasenunterschiede zur mittleren SST-Phase.
  for (P in unique(c(75.8, Pm))) {
    z <- mat_ph(Y, t, P, quad)
    cat(sprintf("P = %.1f: SST phases (deg, 0 = max at the window centre) %s; amplitudes/sd %s\n",
        P, paste(S4, round(Arg(z)*180/pi), collapse = ", "),
        paste(round(Mod(z)/apply(Y, 2, sd), 2), collapse = ", ")))
    m <- circmean(z)
    ex <- list(Sahel_rain = sah[as.character(yrs[ok])], AMO_PSL = amo[as.character(yrs[ok])], CT = NULL)
    for (nm in c("Sahel_rain", "AMO_PSL")) {
      v <- ex[[nm]]
      if (!any(is.na(v)) && length(v) == N) {
        zz <- phasor(as.numeric(v), t, P, quad)
        cat(sprintf("   %s: phase %.0f deg, difference to SST mean %.0f deg, amplitude/sd %.2f\n", nm,
            Arg(zz)*180/pi, dphi(zz, exp(1i*m))*180/pi, Mod(zz)/sd(v)))
      }
    }
    for (nm in CT) {
      zz <- phasor(A[ok, nm], t, P, quad)
      cat(sprintf("   control %s: difference to SST mean %.0f deg, amplitude/sd %.2f\n", nm,
          dphi(zz, exp(1i*m))*180/pi, Mod(zz)/sd(A[ok, nm])))
    }
  }
  invisible(list(Rp = Rp, S = S, Pm = Pm, R758 = R758, p_max = p_max, p_758 = p_758))
}
# Drei Läufe: 1901-2019 linear (Hauptlauf), 1901-2019 quadratisch, 1950-2019 linear. Entscheidung
# nach der Vorabregel am Hauptlauf.
sink(here::here("longrecord", "out", "q12_log.txt"), split = TRUE)
r1 <- run(1901, 2019, FALSE)
r2 <- run(1901, 2019, TRUE)
r3 <- run(1950, 2019, FALSE)
cat(sprintf("\nDECISION (primary, 1901-2019 linear): common phase-locked mode: %s; consistent with 75.8 (max within 65-90 and p(75.8) < .05): %s (max at %d yr, p_max %.3f, p_75.8 %.3f)\n",
    r1$p_max < .05, r1$p_max < .05 && r1$Pm >= 65 && r1$Pm <= 90 && r1$p_758 < .05, r1$Pm, r1$p_max,
    r1$p_758))
sink()
saveRDS(list(r1 = r1, r2 = r2, r3 = r3), here::here("longrecord", "out", "q12_results.rds"))
