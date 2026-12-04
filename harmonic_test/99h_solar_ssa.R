# 99h_solar_ssa.R -- PREREG_solar_ssa.md. Run: Rscript 99h_solar_ssa.R (from harmonic_test/)
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript harmonic_test/99h_solar_ssa.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   data/solar/SN_d_tot_V2.0.csv (SILSO)
# Erzeugt: out/solar_ssa_log.txt
# Vorher auszuführen: nichts (läuft allein)
# ------------------------------------------------------------------------------------
# 99h: Ist die 65-Monate-Komponente in Alfs Sonnen-SSA eine Oberschwingung des Sonnenfleckenzyklus
# (Schwabe-Zyklus)? Schutzzeile: tägliche SILSO-Datei muss in data/solar liegen.
for (f in c("data/solar/SN_d_tot_V2.0.csv")) if (!file.exists(here::here("harmonic_test", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "data/solar/SN_d_tot_V2.0.csv" = "SILSO-Sonnenflecken laden"))
suppressMessages({
  library(Rssa)
  library(mgcv)
  library(zoo)
})
set.seed(2026)
dir.create(here::here("harmonic_test", "out"), showWarnings = FALSE)
# Sonnenleistung aus den täglichen Sonnenflecken wie in 99a (Spline, GAM, Umrechnung in TSI).
sn <- read.csv2(here::here("harmonic_test", "data", "solar", "SN_d_tot_V2.0.csv"), header = FALSE,
    col.names = c("year","month","day","dec_date","SN","SN_err","N_obs","Nr_st"), dec = ".")
sn$SN[sn$SN < 0] <- NA
sn$dt.mnth <- sn$year + (sn$month - 1)/12
sn$dec.yr <- sn$dt.mnth + sn$day/365.25
d <- sn[!is.na(sn$SN) & sn$SN > 0, ]
sp <- spline(x = d$dec.yr, y = d$SN, xout = seq(d$dec.yr[1], tail(d$dec.yr, 1), by = 1/365.24))
SP <- data.frame(dec.yr = sp$x, SP.intpl = pmax(sp$y, 0))
g <- mgcv::gam(SP.intpl ~ s(dec.yr, k = 60), data = SP, family = mgcv::negbin(1), scale = 1)
SP$fit <- exp(predict(g))
SP$dt.mnth <- as.numeric(as.yearmon(SP$dec.yr))
SPm <- aggregate(fit ~ dt.mnth, SP, mean)
a <- 1365.66
b <- 0.0136
c2 <- -0.0000076
SPm$TSI <- 1000*(a + b*SPm$fit + c2*SPm$fit^2)/a
SPm$SI <- SPm$TSI - mean(SPm$TSI)
# Ab hier alle Ausgaben auch in solar_ssa_log.txt schreiben. Alf: N = 2507 Monate, Fenster L = 835;
# hier zur Kontrolle.
sink(here::here("harmonic_test", "out", "solar_ssa_log.txt"), split = TRUE)
N <- nrow(SPm)
L <- floor(N/3)
cat(sprintf("series %.2f-%.2f, N = %d (Alf: 2507), L = %d (Alf: 835)\n", min(SPm$dt.mnth),
    max(SPm$dt.mnth), N, L))
# Alfs Komponentengruppen.
grp <- list(g12 = 1:2, g14 = 1:4, g56 = 5:6, g78 = 7:8, g710 = 7:10, g1112 = 11:12)
# SSA mit Anteilen der Eigenwerte und ESPRIT-Perioden je Gruppe, in Monaten.
ssa_report <- function(x, label, groups = grp) {
  s <- ssa(x, L = L)
  ev <- s$sigma^2/sum(s$sigma^2)
  pe <- parestimate(s, groups = groups, method = "esprit")
  per <- sapply(seq_along(groups), function(i) {
    r <- pe[[i]]$periods
    if (is.null(r)) pe$periods[i] else r[1]
  })
  per <- tryCatch(sapply(pe, function(z) if (is.list(z)) z$periods[1] else z[1]), error = function(e) per)
  cat(sprintf("\n[%s] eigenvalue shares %%, components 1-14: %s\n", label,
      paste(round(100*ev[1:14], 2), collapse = " ")))
  cat("[", label, "] ESPRIT periods (months) per group: ",
      paste(names(groups), round(unlist(lapply(seq_along(groups),
          function(i) {
            z <- try(pe[[i]]$periods, silent = TRUE)
            if (inherits(z, "try-error") || is.null(z)) NA else z[1]
          })), 1), collapse = "; "), "\n", sep = "")
  invisible(list(s = s, ev = ev))
}
# S1: Reproduktion. Kommt für die Gruppe 11:12 etwa 65 Monate heraus (plus/minus 7)? Und wie verhält
# sich ihre Periode zur Hauptperiode (Gruppe 1:2)? Verhältnis 0,5 würde eine zweite Oberschwingung
# (Harmonische) bedeuten.
cat("\n=== S1 reproduction (SI, Alf's groups) ===\n")
r1 <- ssa_report(SPm$SI, "SI")
w <- wcor(r1$s, groups = 1:20)
cat("w-correlation of component 11 with 12:", round(w[11, 12], 2), "; with 9,10,13,14:",
    round(w[11, c(9, 10, 13, 14)], 2), "\n")
cat("period ratio group 11:12 / group 1:2 is computed below\n")
pe <- parestimate(r1$s, groups = grp, method = "esprit")
P <- sapply(seq_along(grp), function(i) pe[[i]]$periods[1])
if (!is.list(pe[[1]])) P <- pe$periods
print(round(P, 1))
S1 <- abs(P[6] - 65) <= 7
ratio <- P[6]/P[1]
cat(sprintf("S1: group 11:12 period %.1f months (Alf 65); reproduced within 65 +- 7: %s; ratio to group 1:2 (%.1f) = %.3f\n",
    P[6], S1, P[1], ratio))
# S2: Kontrolle mit der linearen Sonnenflecken-Kurve (ohne den quadratischen Term der
# TSI-Umrechnung). Gibt es dort ein Paar nahe 65 Monaten? Dann käme die Komponente aus der Form des
# Zyklus, nicht aus der Quadrat-Umrechnung.
cat("\n=== S2 linear control: SSA of the monthly sunspot fit (no quadratic term) ===\n")
r2 <- ssa_report(SPm$fit, "fit")
pe2 <- parestimate(r2$s, groups = grp, method = "esprit")
P2 <- if (!is.list(pe2[[1]])) pe2$periods else sapply(seq_along(grp), function(i) pe2[[i]]$periods[1])
print(round(P2, 1))
q <- c2*max(SPm$fit)/b
cat(sprintf("quadratic/linear term at the largest monthly sunspot value (%.0f): %.3f\n", max(SPm$fit), q))
# is there any component pair in fit with period within 10 % of Alf's 65 months? scan pairs k,k+1 for k = 3..16
pairs <- lapply(3:16, function(k) k:(k + 1))
names(pairs) <- paste0("g", sapply(pairs, function(p) paste(p, collapse = "_")))
pp <- parestimate(r2$s, groups = pairs, method = "esprit")
Pp <- if (!is.list(pp[[1]])) pp$periods else sapply(seq_along(pairs), function(i) pp[[i]]$periods[1])
cat("fit: pairs k,k+1 ESPRIT periods (months):\n")
print(setNames(round(Pp, 1), names(pairs)))
near <- which(abs(Pp - P[6])/P[6] <= .10)
cat("pairs within 10 % of the SI 11:12 period:", if (length(near)) names(pairs)[near] else "none", "\n")
S2 <- length(near) > 0
# S3: Periodogramm der monatlichen Sonnenflecken-Kurve. Liegen Gipfel bei der Hälfte oder einem
# Drittel der Hauptperiode? Das wären Oberschwingungen.
cat("\n=== S3 periodogram of the monthly sunspot fit ===\n")
x <- SPm$fit - mean(SPm$fit)
n <- length(x)
w8 <- 0.5 - 0.5*cos(2*pi*(0:(n - 1))/(n - 1))
nf <- 2^15
X <- fft(c(x*w8, rep(0, nf - n)))
pw <- Mod(X)^2
fr <- (0:(nf - 1))/nf*12  # cycles per year
sel <- which(fr > 0.04 & fr < 1.2)
pk <- sel[which(diff(sign(diff(pw[sel]))) == -2) + 1]
pk <- pk[order(-pw[pk])][1:8]
tab <- data.frame(period_yr = round(1/fr[pk], 2), power_rel = round(pw[pk]/max(pw[pk]), 3))
print(tab[order(-tab$power_rel), ], row.names = FALSE)
P1 <- tab$period_yr[1]
cat(sprintf("main peak %.2f yr; peaks within 5 %% of P1/2 = %.2f: %s; of P1/3 = %.2f: %s\n", P1,
    P1/2, paste(tab$period_yr[abs(tab$period_yr - P1/2) < .05*P1/2], collapse = ","), P1/3,
    paste(tab$period_yr[abs(tab$period_yr - P1/3) < .05*P1/3], collapse = ",")))
# S4: Synthetische, streng periodische Kurve mit der mittleren Zyklusform und der Periode 10,8 Jahre
# (129,5 Monate). Wenn die SSA daraus ebenfalls ein Paar bei halber Periode macht, ist das ein
# Artefakt der Zyklusform.
cat("\n=== S4 synthetic strictly periodic template (average Schwabe cycle shape, period 10.8 yr = 129.5 months) ===\n")
mn <- which(diff(sign(diff(SPm$fit))) == 2) + 1
cyc <- lapply(seq_len(length(mn) - 1), function(i) {
  v <- SPm$fit[mn[i]:mn[i + 1]]
  approx(seq(0, 1, length.out = length(v)), v, xout = seq(0, 1, length.out = 130))$y
})
tmpl <- rowMeans(do.call(cbind, cyc))
cat("cycles averaged:", length(cyc), "; minima spacing (months) mean", round(mean(diff(mn)), 1), "\n")
Pm <- 129.5
ts <- ((0:(N - 1)) %% Pm)/Pm
syn <- approx(seq(0, 1, length.out = 130), tmpl, xout = ts, rule = 2)$y
syn <- syn - mean(syn)
r4 <- ssa_report(syn, "synthetic", groups = pairs)
ps <- parestimate(r4$s, groups = pairs, method = "esprit")
Ps <- if (!is.list(ps[[1]])) ps$periods else sapply(seq_along(pairs), function(i) ps[[i]]$periods[1])
cat("synthetic: pairs k,k+1 ESPRIT periods (months):\n")
print(setNames(round(Ps, 1), names(pairs)))
nearS <- which(abs(Ps - Pm/2)/(Pm/2) <= .10)
cat(sprintf("pairs within 10 %% of P/2 = %.1f months: %s\n", Pm/2,
    if (length(nearS)) paste(names(pairs)[nearS], collapse = ",") else "none"))
S4 <- length(nearS) > 0
# S5: Code-Kontrolle. In R ist mean(128, 147) nicht das Mittel der beiden Zahlen (das zweite
# Argument wird als trim gelesen); richtig ist mean(c(128, 147)).
cat("\n=== S5 code check ===\n")
cat("mean(128, 147) =", mean(128, 147), "; mean(c(128, 147)) =", mean(c(128, 147)),
    "; mean(100, 127) =", mean(100, 127), "; mean(c(100, 127)) =", mean(c(100, 127)), "\n")
# Entscheidung nach der Vorabregel: nur wenn S1 reproduziert wird, das Verhältnis 0,5 plus/minus
# 0,05 beträgt und S2 oder S4 ein Paar findet, gilt die Komponente als Oberschwingung der
# Zyklusform.
verdict <- if (S1 && abs(ratio - 0.5) <= .05 && (S2 || S4)) "harmonic of the Schwabe waveform, not an independent oscillation" else if (S1 && !S2 && !S4) "independent oscillation, not explained by waveform" else "undecided"
cat(sprintf("\nDECISION: S1 reproduced %s; ratio %.3f within 0.5 +- 0.05: %s; S2 (component in sunspot fit within 10 %%): %s; S4 (pair near P/2 in the synthetic template): %s -> %s\n",
    S1, ratio, abs(ratio - 0.5) <= .05, S2, S4, verdict))
sink()
