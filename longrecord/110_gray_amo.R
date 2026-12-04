# 110_gray_amo.R -- Q11a-d of PREREG_longrecord.md. Run: Rscript 110_gray_amo.R  (from this folder)
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript longrecord/110_gray_amo.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   data/amo-gray2004.txt
# Erzeugt: out/q11_log.txt; out/q11_results.rds
# Vorher auszuführen: nichts (läuft allein)
# ------------------------------------------------------------------------------------
# parallel: mehrere Prozessorkerne (NC = 6). Fester Zufallsstart mit Generator, der in parallelen
# Läufen unabhängige Ströme liefert.
suppressMessages(library(parallel))
set.seed(2026, kind = "L'Ecuyer-CMRG")
NC <- 6
# Gray et al. 2004: AMO-Rekonstruktion aus Baumringen, 1567-1990 (424 Jahre). Die Datei wird
# zeilenweise gelesen; Kopfzeilen werden übersprungen.
L <- readLines(here::here("longrecord", "data", "amo-gray2004.txt"), encoding = "latin1")
L <- L[(grep("^Year", L)[1] + 1):length(L)]
L <- trimws(L[grepl("^[0-9]{4}", L)])
p <- strsplit(L, "[ \t]+")
yr <- as.integer(sapply(p, `[`, 1))
ssta <- as.numeric(sapply(p, `[`, 2))
amo <- suppressWarnings(as.numeric(sapply(p, function(z) if (length(z) >= 3) z[3] else NA)))
N <- length(ssta)
# Kontrolle: Länge und Jahre müssen stimmen, sonst Abbruch.
stopifnot(N == 424, yr[1] == 1567, yr[N] == 1990)
y <- ssta
t <- yr
# Alle Ausgaben auch in q11_log.txt.
sink(here::here("longrecord", "out", "q11_log.txt"), split = TRUE)
cat("R1 Gray SSTA: N =", N, " mean", round(mean(y), 3), "sd", round(sd(y), 3), "\n")
# Perioden des Haupttests 60 bis 100 Jahre; Pw = 50 bis 150 für die Breite des Gipfels.
Pg <- seq(60, 100, by = 1)
Pw <- 50:150
# AIC-Gewinn je Periode: Trend (linear) plus Sinus gegenüber nur Trend.
gain <- function(y, t, Ps) {
  X0 <- cbind(1, t)
  r0 <- sum(lm.fit(X0, y)$residuals^2)
  sapply(Ps, function(P) {
    w0 <- 2*pi/P
    r1 <- sum(lm.fit(cbind(X0, cos(w0*t), sin(w0*t)), y)$residuals^2)
    length(y)*log(r0/r1) - 4
  })
}
mxg <- function(y, t = yr) max(gain(y, t, Pg))
# Q11a: Gibt es in der Baumring-AMO einen Gipfel bei 60-100 Jahren, der über dem Rauschen liegt?
# Maximaler AIC-Gewinn der echten Reihe.
obs <- mxg(y)
gw <- gain(y, yr, Pw)
cat(sprintf("\n=== Q11a === max AIC gain in 60-100 yr: %.1f at P = %d yr (all 50-150: max %.1f at %d)\n",
    obs, Pg[which.max(gain(y, yr, Pg))], max(gw), Pw[which.max(gw)]))
# Rauschmodelle für die Zufallsreihen: AR(1), AR(2) und ARFIMA (Langzeitgedächtnis, Parameter d aus
# der Spektralschätzung GPH). Das Langzeitgedächtnis erzeugt schon allein langsame Schwankungen.
r <- resid(lm(y ~ t))
ac <- function(z) {
  z <- z - mean(z)
  sum(z[-1]*z[-length(z)])/sum(z^2)
}
ph1 <- ac(r)
a2 <- ar(r, order.max = 2, aic = FALSE, method = "yule-walker")
I <- Mod(fft(r))^2/N
k <- 1:floor(N^0.5)
lam <- 2*pi*k/N
dhat <- unname(-coef(lm(log(I[k + 1]) ~ log(4*sin(lam/2)^2)))[2]/2)
dd <- min(max(dhat, 0), 0.45)
cat(sprintf("AR(1) phi %.2f, AR(2) %.2f/%.2f, GPH d %.2f (used %.2f)\n", ph1, a2$ar[1], a2$ar[2], dhat, dd))
psi <- numeric(N)
psi[1] <- 1
for (j in 2:N) psi[j] <- psi[j - 1]*(j - 2 + dd)/(j - 1)
sdr <- sd(r)
# Drei Zufallsgeneratoren, jeder mit derselben Streuung wie die Reste.
g_ar1 <- function() as.numeric(stats::filter(rnorm(N + 200, 0, sdr*sqrt(1 - ph1^2)), ph1,
    method = "recursive"))[-(1:200)]
g_ar2 <- function() {
  x <- as.numeric(arima.sim(list(ar = a2$ar), N, sd = 1))
  sdr*(x - mean(x))/sd(x)
}
g_ff <- function() {
  x <- as.numeric(stats::filter(rnorm(2*N), psi, sides = 1)[(N + 1):(2*N)])
  sdr*(x - mean(x))/sd(x)
}
# p-Wert gegen jedes der drei Rauschmodelle (2000 Zufallsreihen, parallel). Q11a ist erfüllt, wenn
# alle drei p unter 0,05 liegen.
pv <- sapply(list(AR1 = g_ar1, AR2 = g_ar2, ARFIMA = g_ff),
    function(g) mean(unlist(mclapply(1:2000, function(i) mxg(g()), mc.cores = NC)) >= obs))
print(round(pv, 4))
Q11a <- all(pv < .05)
cat("Q11a verdict (p < 0.05 against all three):", Q11a, "\n")
# Q11b: Wie genau ist die Periode bestimmt? Profil-Intervall aus dem AIC (Abfall um 3,84) und
# Block-Bootstrap (10-Jahre-Blöcke).
cat("\n=== Q11b period uncertainty ===\n")
Pb <- Pw[which.max(gw)]
ok <- gw >= max(gw) - 3.84
cat(sprintf("best P (50-150) %d yr; profile 95%% interval %d - %d yr; 75.8 inside: %s\n", Pb,
    min(Pw[ok]), max(Pw[ok]), 75.8 >= min(Pw[ok]) & 75.8 <= max(Pw[ok])))
Pb2 <- Pg[which.max(gain(y, yr, Pg))]
w0 <- 2*pi/Pb2
Xb <- cbind(1, t, cos(w0*t), sin(w0*t))
fit_b <- Xb %*% qr.solve(Xb, y)
res_b <- y - fit_b
bs <- unlist(mclapply(1:1000, function(i) {
  st <- sample(1:(N - 9), ceiling(N/10), replace = TRUE)
  e <- unlist(lapply(st, function(s) res_b[s:(s + 9)]))[1:N]
  yy <- fit_b + e
  Pg[which.max(gain(yy, t, Pg))]
}, mc.cores = NC))
q <- quantile(bs, c(.025, .975))
cat(sprintf("block bootstrap (10-yr blocks) period in 60-100: median %d, 95%% %d - %d, share at boundary %.0f %%; 75.8 inside: %s\n",
    median(bs), q[1], q[2], 100*mean(bs %in% c(60, 100)), 75.8 >= q[1] & 75.8 <= q[2]))
# Verträglich mit 75,8 Jahren? Und "bestimmt" nur, wenn beide Intervalle ganz in 65-90 Jahren
# liegen.
Q11b_cons <- (75.8 >= min(Pw[ok]) & 75.8 <= max(Pw[ok]) & 75.8 >= q[1] & 75.8 <= q[2])
Q11b_det <- (min(Pw[ok]) >= 65 & max(Pw[ok]) <= 90 & q[1] >= 65 & q[2] <= 90)
cat("consistent with 75.8:", Q11b_cons, "; period determined (both inside 65-90):", Q11b_det, "\n")
# Q11c: Stabilität. Reihe in zwei Hälften teilen (bis 1778 und ab 1779), jede für sich anpassen.
# Stimmen Periode und Phase überein, und sagt die eine Hälfte die andere voraus (Skill)?
cat("\n=== Q11c stability and out-of-sample ===\n")
h1 <- yr <= 1778
h2 <- !h1
fitP <- function(yy, tt) {
  g <- gain(yy, tt, 50:100)
  P <- (50:100)[which.max(g)]
  w0 <- 2*pi/P
  X <- cbind(1, tt, cos(w0*tt), sin(w0*tt))
  co <- qr.solve(X, yy)
  list(P = P, co = co, w0 = w0, g = max(g))
}
f1 <- fitP(y[h1], t[h1])
f2 <- fitP(y[h2], t[h2])
cat(sprintf("half 1 (1567-1778): P = %d, gain %.1f;  half 2 (1779-1990): P = %d, gain %.1f; period difference %.0f %%\n",
    f1$P, f1$g, f2$P, f2$g, 100*abs(f1$P - f2$P)/mean(c(f1$P, f2$P))))
pred <- function(f, tn) f$co[1] + f$co[2]*tn + f$co[3]*cos(f$w0*tn) + f$co[4]*sin(f$w0*tn)
# Skill = 1 - MSE / MSE des Trainingsmittels. Positiv = besser als die einfache
# Mittelwert-Vorhersage.
skill <- function(f, tr, te) {
  m <- mean((y[te] - pred(f, t[te]))^2)
  c0 <- mean((y[te] - mean(y[tr]))^2)
  1 - m/c0
}
s12 <- skill(f1, h1, h2)
s21 <- skill(f2, h2, h1)
cat(sprintf("out-of-sample skill (1 - MSE/MSE of training mean): fit 1567-1778 -> predict 1779-1990: %.2f; fit 1779-1990 -> predict 1567-1778: %.2f\n",
    s12, s21))
# phase: fit sinus with the half-1 period on half 2 (sin/cos amplitude), compare phase of half-1 fit and of that fit, at common time
# Phase der ersten Hälfte gegen Phase derselben Periode in der zweiten Hälfte.
w1 <- f1$w0
X2 <- cbind(1, t[h2], cos(w1*t[h2]), sin(w1*t[h2]))
c2 <- qr.solve(X2, y[h2])
ph_a <- atan2(-f1$co[4], f1$co[3])
ph_b <- atan2(-c2[4], c2[3])
dph <- abs(((ph_a - ph_b + pi) %% (2*pi)) - pi)*180/pi
amp1 <- sqrt(f1$co[3]^2 + f1$co[4]^2)
amp2 <- sqrt(c2[3]^2 + c2[4]^2)
cat(sprintf("amplitude half 1: %.2f sd, half 2 (at half-1 period): %.2f sd; phase difference at common time axis: %.0f degrees\n",
    amp1, amp2, dph))
Q11c_i <- abs(f1$P - f2$P)/mean(c(f1$P, f2$P)) <= .15 && dph <= 90
Q11c <- Q11c_i && s12 > 0 && s21 > 0
cat("Q11c(i) halves agree (period within 15 %, phase within 90 deg):", Q11c_i,
    "; stable and predictive in both directions:", Q11c, "\n")
# Q11d (nur beschreibend): Überlappung mit der gemessenen AMO (NOAA PSL) 1856-1990. In dieser Zeit
# wurde die Baumring-Reihe kalibriert, daher ist die Übereinstimmung eine Plausibilitätsprüfung,
# kein unabhängiger Test.
cat("\n=== Q11d overlap with instrumental AMO (descriptive) ===\n")
A <- read.table(here::here("longrecord", "data", "amon.us.long.data"), skip = 1, nrows = 168, fill = TRUE)
A[A == -99.99] <- NA
ay <- A[, 1]
am <- rowMeans(A[, 2:13], na.rm = TRUE)
am[is.nan(am)] <- NA
sm <- function(x) as.numeric(stats::filter(x, rep(1/10, 10), sides = 1))
ov <- yr >= 1856 & yr <= 1990
i1 <- match(yr[ov], ay)
r11 <- suppressWarnings(cor(sm(ssta)[ov], sm(am)[i1], use = "complete.obs"))
r1 <- suppressWarnings(cor(ssta[ov], am[i1], use = "complete.obs"))
cat(sprintf("overlap 1856-1990: r(annual) = %.2f; r(10-yr smoothed) = %.2f (calibration period, therefore a sanity check, not a test); instrumental AMO years %d-%d\n",
    r1, r11, min(ay), max(ay)))
# Gesamturteil nach der Vorabregel.
nf <- sum(c(!Q11a, !Q11b_cons, !Q11c))
cat(sprintf("\nOverall (decision rule): Q11a %s, Q11b consistent with 75.8 %s, Q11c %s -> %s\n",
    Q11a, Q11b_cons, Q11c, if (!Q11a) "not supported" else if (nf == 0) "supported" else "present but not stable / not specific to 75.8"))
sink()
saveRDS(list(pv = pv, gw = gw, bs = bs, f1 = f1, f2 = f2, s12 = s12, s21 = s21), here::here("longrecord", "out", "q11_results.rds"))
