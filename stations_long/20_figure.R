# 20_figure.R -- Abbildung zu RESULTS_stations_long.md (Reihen, Alfs feste Phase, Periodensuche)
source("R/alf_tools.R")
e02 <- readRDS("../ocean_basins_clean/out/02_richards_harmonisch.rds"); P0 <- e02$beste_periode; w0 <- 2*pi/P0
tstar <- (atan2(e02$koeffizienten[["beta"]], e02$koeffizienten[["alpha"]]) / w0) %% P0
R <- read.csv("out/10_composite_R.csv"); C <- read.csv("out/10_CET_annual.csv")
D2 <- read.csv("out/10_D2.csv"); D1 <- read.csv("out/10_D1.csv")
smooth21 <- function(y) as.numeric(stats::filter(y, rep(1/21, 21), sides = 2))
panel <- function(D, ttl, cstd, p) {
  plot(D$year, D$y, type = "l", col = "grey70", xlab = "", ylab = "Anomalie (°C)", main = ttl, ylim = range(D$y, na.rm = TRUE) + c(-.2, .2))
  lines(D$year, smooth21(D$y), lwd = 2.5)
  amp <- cstd * sd(D$y); base <- smooth21(D$y); m <- mean(D$y)
  lines(D$year, m + amp * cos(2*pi*(D$year - tstar)/P0), col = "red", lwd = 2)
  legend("topleft", bty = "n", cex = .85, lwd = c(1, 2.5, 2), col = c("grey70", "black", "red"),
      legend = c("Jahreswerte", "21-Jahre-Mittel", sprintf("Alfs Phase, 75,8 J., Amplitude %.2f °C (p = %.3f)", amp, p)))
}
scan <- function(D) { s <- sin_scan((D$y - mean(D$y))/sd(D$y), D$year, 40:120, 1); s }
png("out/stations_fig.png", 2200, 2400, res = 200)
layout(matrix(1:3, 3), heights = c(1, 1, 1.15)); par(mar = c(4.5, 4.5, 2.5, 1))
panel(R, sprintf("Komposit aus 24 Stationen, Europa, 1744-2026 (unbearbeitete Messwerte)"), D2$c_sd[D2$s == "R"], D2$p[D2$s == "R"])
panel(C, "Zentralengland (CET), 1659-2026", D2$c_sd[D2$s == "C"], D2$p[D2$s == "C"])
sR <- scan(R); sC <- scan(C)
plot(sR$period, sR$dAIC, type = "l", lwd = 2, ylim = c(min(sR$dAIC, sC$dAIC, 0), max(sR$dAIC, sC$dAIC) * 1.05), xlab = "Periode (Jahre)", ylab = "AIC-Gewinn des Sinus", main = "Suche nach einer Periode (40-120 Jahre)")
lines(sC$period, sC$dAIC, lwd = 2, col = "steelblue"); rect(65, -100, 90, 100, col = rgb(1, .8, .8, .35), border = NA)
abline(v = P0, col = "red", lty = 2); abline(h = c(D1$null95[D1$label == "R full"], D1$null95[D1$label == "C full"]), lty = 3, col = c("black", "steelblue"))
legend("topleft", bty = "n", cex = .85, lwd = 2, lty = c(1, 1, 2, 3), col = c("black", "steelblue", "red", "grey40"),
    legend = c("Komposit (24 Stationen)", "CET", "Alfs Periode 75,8", "95 %-Grenze aus Zufallsreihen"))
text(77.5, max(sR$dAIC, sC$dAIC) * .98, "65-90 J.\n(Regel)", cex = .8)
dev.off()
