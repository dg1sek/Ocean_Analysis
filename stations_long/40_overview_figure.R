# 40_overview_figure.R -- Uebersichtsgrafik: (A) Zeitleiste der Reihen, (B) breites Spektrum 3-150 Jahre (EXPLORATIV, nicht vorab festgelegt), (C) beste Perioden je Reihe.
# Spektrum: Sinus-Suche mit AR(1)-Fehlern und quadratischem Trend (faengt die Krümmung der Erwaermung ab); Grenze = 95 % der besten Werte aus 500 AR(1)-Zufallsreihen.
source("R/alf_tools.R"); set.seed(2026)
R <- read.csv("out/10_composite_R.csv"); C <- read.csv("out/10_CET_annual.csv")
per <- 3:150
sp <- function(D, nsim = 500) { y <- (D$y - mean(D$y))/sd(D$y); s <- sin_scan(y, D$year, per, 2); n <- null_scan(y, D$year, per, 2, nsim = nsim)
  list(s = s, lim = as.numeric(quantile(n$best, .95))) }
sR <- sp(R); sC <- sp(C)
peaks <- function(s, lim) { d <- s$dAIC; k <- which(diff(sign(diff(d))) == -2) + 1; k <- k[d[k] > lim]; data.frame(period = s$period[k], dAIC = round(d[k], 1)) }
cat("Grenze (95 % der besten Werte): Komposit", round(sR$lim, 1), " CET", round(sC$lim, 1), "\n")
cat("\nSpitzen ueber der Grenze, Komposit 1744-2026 (quadratischer Trend):\n"); print(peaks(sR$s, sR$lim), row.names = FALSE)
cat("\nSpitzen ueber der Grenze, CET 1659-2026 (quadratischer Trend):\n"); print(peaks(sC$s, sC$lim), row.names = FALSE)
cat("\nIn 65-90 Jahren: bester Wert Komposit", round(max(sR$s$dAIC[sR$s$period %in% 65:90]), 1), " CET", round(max(sC$s$dAIC[sC$s$period %in% 65:90]), 1), "\n")
saveRDS(list(R = sR, C = sC), "out/40_spectra.rds")

blue <- "#257de0"; orange <- "#f47230"; violet <- "#6a4ce2"; grey <- "#8a8a8a"; ink <- "#191919"
png("out/overview_fig.png", 2400, 3000, res = 220)
layout(matrix(1:3, 3), heights = c(1.15, 1, 0.95)); par(mar = c(3, 19, 3, 1.5), col.axis = "#444444", family = "sans")
# ---- A Zeitleiste
rows <- data.frame(
  lab = c("Schnee (Random Forest, Modell)", "Winter Europa (Rekonstruktion)", "AMO (Baumringe, Rekonstr.)", "Muscheln Island (Proxy, ab 649)",
          "Paris (Rousseau, nicht geladen)", "Zentralengland CET", "De Bilt", "Uppsala (zusammengesetzt)", "Padua", "24 Stationen, Mittel", "Alfs Mittelmeer-Reihe (SST)"),
  from = c(1421, 1500, 1567, 1400, 1658, 1659, 1706, 1722, 1725, 1744, 1850), to = c(2008, 2004, 1990, 2005, 2018, 2026, 2026, 2025, 2009, 2026, 2026),
  st = c("model", "model", "model", "proxy", "none", "meas", "meas", "meas", "meas", "meas", "meas"), stringsAsFactors = FALSE)
col <- c(model = grey, proxy = violet, none = "#cccccc", meas = blue)
plot(NA, xlim = c(1400, 2030), ylim = c(nrow(rows) + .5, .5), yaxt = "n", xlab = "", ylab = "", main = "A  Welche Reihen es gibt und was wir davon nutzen", bty = "n", cex.main = 1.1, xaxs = "i")
abline(v = seq(1400, 2000, 100), col = "#eeeeee"); axis(2, at = 1:nrow(rows), labels = rows$lab, las = 1, tick = FALSE, cex.axis = .82)
for (i in 1:nrow(rows)) { r <- rows[i, ]; rect(r$from, i - .32, r$to, i + .32, col = if (r$st == "none") NA else col[r$st], border = col[r$st], lwd = 1.5, lty = if (r$st == "none") 2 else 1) }
rect(1659, 6 - .32, 1722, 6 + .32, col = "#ffffff", border = blue, density = 25, angle = 45, lwd = 1)   # CET vor 1722: Tagebuecher
rect(1722, 8 - .32, 1749, 8 + .32, col = "#ffffff", border = blue, density = 25, angle = 45, lwd = 1)   # Uppsala: zusammengesetzt
text(1403, 4, "ab 649 (links)", adj = 0, col = "white", cex = .7)
legend("bottomleft", bty = "n", cex = .8, fill = c(blue, grey, violet), border = NA, legend = c("gemessen (genutzt)", "Modell / Rekonstruktion (herausgenommen)", "indirekter Proxy (Muscheln)"))
text(1690, 6.55, "schraffiert: Tagebücher/Nachbarstationen", cex = .65, col = "#555555", adj = .5)
# ---- B Spektrum
par(mar = c(5.5, 5, 3, 1.5))
ymax <- max(sR$s$dAIC, sC$s$dAIC) * 1.12
plot(NA, xlim = c(3, 150), ylim = c(min(sR$s$dAIC, sC$s$dAIC), ymax), log = "x", xlab = "Periode (Jahre, logarithmische Achse)", ylab = "Gewinn des Sinus (AIC)", main = "B  Welche Perioden stecken in den Messreihen? (explorativ, 3–150 Jahre)", cex.main = 1.1, bty = "n")
rect(65, -100, 90, 100, col = rgb(.96, .45, .19, .12), border = NA)
lines(sC$s$period, sC$s$dAIC, col = blue, lwd = 2.4); lines(sR$s$period, sR$s$dAIC, col = orange, lwd = 2.4)
abline(h = c(sC$lim, sR$lim), lty = 3, col = c(blue, orange)); abline(v = 75.8, lty = 2, col = ink)
text(75.8, ymax, "Alfs 75,8", adj = c(1.1, 1), cex = .75)
lab_pk <- function(s, lim, colr, dy) { p <- peaks(s, lim); if (nrow(p)) for (i in 1:nrow(p)) text(p$period[i], p$dAIC[i] + dy, sprintf("%d J.", p$period[i]), col = ink, cex = .75, font = 2) }
lab_pk(sC$s, sC$lim, blue, ymax * .045); lab_pk(sR$s, sR$lim, orange, ymax * .045)
legend("topleft", bty = "n", cex = .8, lwd = 2.4, col = c(blue, orange), legend = c("Zentralengland 1659–2026", "24 Stationen 1744–2026"))
mtext("gepunktet: 95 %-Grenze für den besten Wert der ganzen Suche; rosa: 65–90 Jahre", side = 1, line = 4, cex = .65, col = "#555555", adj = 1)
# ---- C beste Perioden je Reihe
par(mar = c(5.5, 19, 3, 1.5))
Cs <- data.frame(lab = c("Alfs Mittelmeer (Sinus 74\u201380)", "Zentralengland, Regel (linear)", "Zentralengland, quadr. Trend", "Zentralengland, 2. Spitze (linear)", "24 Stationen, Regel (linear)", "24 Stationen, quadr. Trend", "Winter Europa (Rekonstr.)", "AMO (Rekonstr.)", "Muscheln Island (Proxy)"),
  p = c(77, 94, 96, 72, 117, 105, 94, 94, 54), lo = c(74, NA, NA, NA, NA, NA, 77, 93, NA), hi = c(80, NA, NA, NA, NA, NA, 105, 96, NA),
  st = c("meas", "meas", "meas", "meas", "meas", "meas", "model", "model", "proxy"), sig = c("p .007", "p .007", "p < .05", "", "p .049", "p < .05", "p .14", "p .003", "p .07"), stringsAsFactors = FALSE)
plot(NA, xlim = c(40, 125), ylim = c(nrow(Cs) + .5, .5), yaxt = "n", xlab = "Beste Periode (Jahre)", ylab = "", main = "C  Beste Perioden je Reihe: nirgends eine stabile Linie bei 75,8", cex.main = 1.1, bty = "n")
rect(65, 0, 90, 10, col = rgb(.96, .45, .19, .12), border = NA); abline(v = 75.8, lty = 2, col = ink)
axis(2, at = 1:nrow(Cs), labels = Cs$lab, las = 1, tick = FALSE, cex.axis = .82)
for (i in 1:nrow(Cs)) { r <- Cs[i, ]; cc <- col[r$st]; if (!is.na(r$lo)) segments(r$lo, i, r$hi, i, col = cc, lwd = 3)
  points(r$p, i, pch = if (r$st == "meas") 19 else 21, bg = "white", col = cc, cex = 1.7, lwd = 2); text(max(r$p, r$hi, na.rm = TRUE) + 2.5, i, paste0(r$p, " J.  ", r$sig), adj = 0, cex = .75, col = ink) }
mtext("Strich: Bereich/Hälften (Alf: Fit-Spanne; Winter: Hälften 77 und 105; AMO: Konfidenz 93–96). Offene Kreise: Rekonstruktion oder Proxy.", side = 1, line = 4, cex = .62, col = "#555555", adj = 1)
dev.off()
