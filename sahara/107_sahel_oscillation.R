# 107_sahel_oscillation.R -- Q9 of PREREG_sahara.md Addition 4. Sahel JJAS rain (GPCC 1901-2019): oscillation vs regime change vs long memory. Run: Rscript 107_sahel_oscillation.R
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript sahara/107_sahel_oscillation.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   GPCC-Datei (GPCC_FILE, Standard data/gpcc_v2020_1x1.nc)
# Erzeugt: out/q9_log.txt; out/q9_results.rds
# Vorher auszuführen: nichts (läuft allein), muss aber VOR longrecord/111 laufen
# ------------------------------------------------------------------------------------
# ncdf4 liest GPCC, parallel rechnet auf mehreren Kernen.
suppressMessages({
  library(ncdf4)
  library(parallel)
})
set.seed(2026, kind = "L'Ecuyer-CMRG")
# Q9: Ist die Regenschwankung im Sahel eine Schwingung oder ein Regimewechsel (Sprung)? GPCC-Datei
# (Pfad über GPCC_FILE änderbar).
GP <- Sys.getenv("GPCC_FILE", here::here("sahara", "data", "gpcc_v2020_1x1.nc"))
# Schutzzeile: Die GPCC-Datei ist nicht im Repo.
if (!file.exists(GP)) stop("Datei fehlt: ", GP, " -- GPCC v2020 1 Grad laden (siehe sahara/README) oder Pfad per GPCC_FILE angeben")
# GPCC-Regen im Band 10-20 N (zwei Teile zusammengesetzt), flächengewichtet; R = Regen
# Juni-September je Jahr 1901-2019.
g <- nc_open(GP)
ga <- g$dim$lat$vals
gt <- as.Date(g$dim$time$vals, origin = "1800-01-01")
la_i <- which(ga >= 10 & ga <= 20)
G1 <- ncvar_get(g, "precip", start = c(1, min(la_i), 1), count = c(41, length(la_i), -1))
G2 <- ncvar_get(g, "precip", start = c(344, min(la_i), 1), count = c(17, length(la_i), -1))
nc_close(g)
GG <- array(NA_real_, c(58, dim(G1)[2], dim(G1)[3]))
GG[1:17, , ] <- G2
GG[18:58, , ] <- G1
w <- cos(ga[la_i]*pi/180)
mm <- apply(GG, 3, function(m) {
  m[m < 0 | m > 5000] <- NA
  weighted.mean(m, matrix(rep(w, each = nrow(m)), nrow(m)), na.rm = TRUE)
})
gy <- as.integer(format(gt, "%Y"))
gm <- as.integer(format(gt, "%m"))
yg <- 1901:2019
R <- sapply(yg, function(y) sum(mm[gy == y & gm %in% 6:9]))
N <- length(R)
cat("N =", N, " mean", round(mean(R)), "mm, sd", round(sd(R)), "\n")
# ---- models: each fit(train_t, train_y) returns a predictor function of t
# Vier Modelle, jedes lernt aus Trainingsjahren und liefert eine Vorhersagefunktion: M1 linearer
# Trend, M2 Trend plus Sinus (Periode 60-100), M3 Trend plus Sprung (Jahr 1930-1990 gesucht), M4
# Trend mit Knick (Jahr gesucht).
fitlm <- function(X, y) {
  co <- qr.solve(X, y)
  co
}
f1 <- function(t, y) {
  co <- fitlm(cbind(1, t), y)
  function(tn) co[1] + co[2]*tn
}
f2 <- function(t, y, Ps = 60:100) {
  best <- NULL
  for (P in Ps) {
    w0 <- 2*pi/P
    X <- cbind(1, t, cos(w0*t), sin(w0*t))
    co <- fitlm(X, y)
    r <- sum((y - X %*% co)^2)
    if (is.null(best) || r < best$r) best <- list(r = r, co = co, w0 = w0, P = P)
  }
  function(tn) best$co[1] + best$co[2]*tn + best$co[3]*cos(best$w0*tn) + best$co[4]*sin(best$w0*tn)
}
# Kandidatenjahre für Sprung und Knick; mindestens 10 Trainingsjahre auf jeder Seite.
cs <- 1930:1990
ok_c <- function(t) cs[cs >= min(t) + 10 & cs <= max(t) - 10]   # candidate break years need >= 10 training years on each side
f3 <- function(t, y) {
  best <- NULL
  for (c0 in ok_c(t)) {
    X <- cbind(1, t, as.numeric(t >= c0))
    co <- fitlm(X, y)
    r <- sum((y - X %*% co)^2)
    if (is.null(best) || r < best$r) best <- list(r = r, co = co, c0 = c0)
  }
  function(tn) best$co[1] + best$co[2]*tn + best$co[3]*(tn >= best$c0)
}
f4 <- function(t, y) {
  best <- NULL
  for (c0 in ok_c(t)) {
    X <- cbind(1, t, pmax(t - c0, 0))
    co <- fitlm(X, y)
    r <- sum((y - X %*% co)^2)
    if (is.null(best) || r < best$r) best <- list(r = r, co = co, c0 = c0)
  }
  function(tn) best$co[1] + best$co[2]*tn + best$co[3]*pmax(tn - best$c0, 0)
}
fl <- list(M1_linear = f1, M2_sinus = f2, M3_step = f3, M4_broken = f4)
# Ausgaben auch in q9_log.txt.
sink(here::here("sahara", "out", "q9_log.txt"), split = TRUE)
# Q9a: Blockweise Kreuzvalidierung in 6 Blöcken (je Block weglassen, aus dem Rest lernen, Block
# vorhersagen). Kleinster Fehler (RMSE) gewinnt. "Oszillation bevorzugt" nur, wenn M2 mindestens 5 %
# besser ist als das beste andere Modell.
cat("=== Q9a blocked CV (6 blocks) ===\n")
blk <- rep(1:6, times = c(20, 20, 20, 20, 20, 19))
cv <- sapply(fl, function(f) {
  e <- numeric(N)
  for (b in 1:6) {
    i <- blk == b
    p <- f(yg[!i], R[!i])
    e[i] <- R[i] - p(yg[i])
  }
  sqrt(mean(e^2))
})
print(round(cv, 1))
best_other <- min(cv[c(1, 3, 4)])
cat(sprintf("CV-RMSE M2 %.1f vs best other %.1f -> ratio %.3f\n", cv[2], best_other, cv[2]/best_other))
Q9a <- if (cv[2] < .95*best_other) "oscillation favoured" else if (min(cv[3:4]) < .95*min(cv[c(1,
    2)]) ) "step/break favoured" else "not distinguishable"
cat("Q9a verdict:", Q9a, "\n")
# Q9b: Vorwärts-Vorhersage: bis 1960 bzw. 1980 lernen, danach vorhersagen. Skill gegenüber dem
# Mittelwert.
cat("\n=== Q9b forward out-of-sample ===\n")
fw <- NULL
for (cut in c(1960, 1980)) {
  tr <- yg <= cut
  te <- !tr
  for (nm in names(fl)) {
    p <- fl[[nm]](yg[tr], R[tr])
    mse <- mean((R[te] - p(yg[te]))^2)
    clim <- mean((R[te] - mean(R[tr]))^2)
    fw <- rbind(fw, data.frame(train_to = cut, model = nm, rmse = round(sqrt(mse), 1),
        skill_vs_mean = round(1 - mse/clim, 2)))
  }
}
print(fw, row.names = FALSE)
Q9b <- all(sapply(c(1960, 1980), function(cu) {
  s <- fw[fw$train_to == cu, ]
  s$skill_vs_mean[s$model == "M2_sinus"] > 0 && s$rmse[s$model == "M2_sinus"] < min(s$rmse[s$model != "M2_sinus"])
}))
cat("Q9b verdict (M2 skill > 0 and best in both splits):", Q9b, "\n")
# Q9c: Look-elsewhere. Maximaler AIC-Gewinn des Sinus über alle Perioden gegen drei Rauschmodelle:
# ARFIMA (Langzeitgedächtnis, d aus Spektralschätzung GPH), Sprung plus AR(1) und Knick plus AR(1).
# Zufallsreihen, die einen Sprung oder Knick enthalten, aber keine Schwingung, können einen Sinus
# vortäuschen.
cat("\n=== Q9c look-elsewhere, max AIC gain of sinus (P 60-100, step 2.5) ===\n")
Pg <- seq(60, 100, by = 2.5)
mxg <- function(y, t = yg) {
  X0 <- cbind(1, t)
  r0 <- sum(lm.fit(X0, y)$residuals^2)
  max(sapply(Pg, function(P) {
    w0 <- 2*pi/P
    r1 <- sum(lm.fit(cbind(X0, cos(w0*t), sin(w0*t)), y)$residuals^2)
    length(y)*log(r0/r1) - 4
  }))
}
obs <- mxg(R)
cat("data max gain", round(obs, 1), "\n")
Rd <- resid(lm(R ~ yg))
I <- Mod(fft(Rd))^2/N
k <- 1:floor(N^0.5)
lam <- 2*pi*k/N
dhat <- unname(-coef(lm(log(I[k + 1]) ~ log(4*sin(lam/2)^2)))[2]/2*1)
cat(sprintf("GPH estimate d = %.2f (0 = no memory, 0.5 = non-stationary limit)\n", dhat))
dd <- min(max(dhat, 0), 0.45)
psi <- numeric(N)
psi[1] <- 1
for (j in 2:N) psi[j] <- psi[j - 1]*(j - 2 + dd)/(j - 1)
arfima <- function() {
  e <- rnorm(2*N)
  x <- stats::filter(e, psi, sides = 1)[(N + 1):(2*N)]
  as.numeric(x)
}
sd_r <- sd(Rd)
phi <- {
  r <- Rd - mean(Rd)
  sum(r[-1]*r[-N])/sum(r^2)
}
s_arfima <- function() {
  x <- arfima()
  mean(R) + sd_r*(x - mean(x))/sd(x)
}
mk_null <- function(f) {
  p <- f(yg, R)
  mu <- p(yg)
  r <- R - mu
  ph <- {
    z <- r - mean(r)
    sum(z[-1]*z[-N])/sum(z^2)
  }
  s <- sd(r)*sqrt(1 - ph^2)
  function() mu + as.numeric(stats::filter(rnorm(N + 100, 0, s), ph, method = "recursive"))[-(1:100)]
}
nulls <- list(ARFIMA = s_arfima, step_AR1 = mk_null(f3), broken_AR1 = mk_null(f4))
pv <- sapply(nulls, function(g) {
  mg <- unlist(mclapply(1:1000, function(i) mxg(g()), mc.cores = 6))
  mean(mg >= obs)
})
print(round(pv, 3))
Q9c <- all(pv < .05)
cat("Q9c verdict (p < 0.05 against all three):", Q9c, "\n")
# Q9d: Wie genau ist die Periode bestimmt? Profil-Intervall und Block-Bootstrap (10-Jahre-Blöcke).
# "Bestimmt" nur, wenn beide Intervalle in 65-90 Jahren liegen.
cat("\n=== Q9d period uncertainty ===\n")
Pp <- 60:150
gn <- sapply(Pp, function(P) {
  w0 <- 2*pi/P
  X0 <- cbind(1, yg)
  r0 <- sum(lm.fit(X0, R)$residuals^2)
  r1 <- sum(lm.fit(cbind(X0, cos(w0*yg), sin(w0*yg)), R)$residuals^2)
  N*log(r0/r1) - 4
})
ok <- gn >= max(gn) - 3.84
cat(sprintf("best P %d yr (gain %.1f); profile 95%% interval: %d - %d yr\n", Pp[which.max(gn)],
    max(gn), min(Pp[ok]), max(Pp[ok])))
Pb <- Pp[which.max(gn)]
w0 <- 2*pi/Pb
Xb <- cbind(1, yg, cos(w0*yg), sin(w0*yg))
cb <- qr.solve(Xb, R)
fit_b <- Xb %*% cb
res_b <- R - fit_b
bs <- unlist(mclapply(1:1000, function(i) {
  st <- sample(1:(N - 9), ceiling(N/10), replace = TRUE)
  e <- unlist(lapply(st, function(s) res_b[s:(s + 9)]))[1:N]
  y <- fit_b + e
  gg <- sapply(60:100, function(P) {
    w1 <- 2*pi/P
    r1 <- sum(lm.fit(cbind(1, yg, cos(w1*yg), sin(w1*yg)), y)$residuals^2)
    r1
  })
  (60:100)[which.min(gg)]
}, mc.cores = 6))
cat(sprintf("block bootstrap (10-yr blocks) period within 60-100: median %d, 2.5%% %d, 97.5%% %d; share at the 60 or 100 boundary: %.0f %%\n",
    median(bs), quantile(bs, .025), quantile(bs, .975), 100*mean(bs %in% c(60, 100))))
Q9d <- min(Pp[ok]) >= 65 && max(Pp[ok]) <= 90 && quantile(bs, .025) >= 65 && quantile(bs, .975) <= 90
cat("Q9d verdict (both intervals inside 65-90):", Q9d, "\n")
# Gesamturteil nach der Vorabregel (Ergänzung 4): 0 gescheiterte Prüfungen = gestützt, mindestens 2
# = nicht vom Regimewechsel unterscheidbar.
nfail <- sum(c(Q9a != "oscillation favoured", !Q9b, !Q9c))
cat(sprintf("\nOverall (Addition 4 decision rule): fails among Q9a, Q9b, Q9c = %d -> %s\n", nfail,
    if (nfail == 0) "supported" else if (nfail >= 2) "not distinguishable from a regime change" else "hint, unchanged"))
sink()
saveRDS(list(R = R, yg = yg, cv = cv, fw = fw, pv = pv, bs = bs, gn = gn), here::here("sahara", "out", "q9_results.rds"))
