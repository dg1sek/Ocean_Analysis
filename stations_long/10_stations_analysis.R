# 10_stations_analysis.R -- PREREG_stations_long.md: lange gemessene Stationsreihen (Europa), Suche nach einer ~75-jaehrigen Schwingung.
# Aufruf: Rscript 10_stations_analysis.R   (Arbeitsordner = stations_long; erst 01_select_stations.py ausfuehren)
source("R/alf_tools.R")
set.seed(2026)

# ---- Alfs feste Phase (aus der gespeicherten Anpassung, vorab) -------------------------------------
e02 <- readRDS("../ocean_basins_clean/out/02_richards_harmonisch.rds")
P0 <- e02$beste_periode; w0 <- 2 * pi / P0
tstar <- (atan2(e02$koeffizienten[["beta"]], e02$koeffizienten[["alpha"]]) / w0) %% P0
cat(sprintf("Alfs Linie: Periode %.1f, Maximum bei Jahr %.1f (mod %.1f)\n", P0, tstar, P0))

# ---- Reihen bilden -------------------------------------------------------------------------------------
# Stationsmonatswerte -> Monatsanomalie gegen das eigene Monatsmittel 1901-2000 (sonst 1851-1950) -> Jahreswert
# (Mittel der verfuegbaren Monatsanomalien, mindestens 10 Monate).
anomalies <- function(df, ref = c(1901, 2000)) {
  ok <- df$year >= ref[1] & df$year <= ref[2]
  if (length(unique(df$year[ok])) < 50) { ref <- c(1851, 1950); ok <- df$year >= ref[1] & df$year <= ref[2]; attr(df, "ref") <- "1851-1950" }
  cl <- tapply(df$t[ok], df$month[ok], mean)
  df$a <- df$t - cl[as.character(df$month)]
  df
}
annual <- function(df, months = 1:12, minm = 10) {
  d <- df[df$month %in% months, ]
  n <- tapply(d$a, d$year, length); m <- tapply(d$a, d$year, mean)
  data.frame(year = as.integer(names(m)), a = as.numeric(m))[n[names(m)] >= minm, ]
}
build_composite <- function(file, months = 1:12, minm = 10, minst = 3) {
  L <- read.csv(file)
  per <- lapply(split(L, L$id), function(d) annual(anomalies(d), months, minm))
  wide <- do.call(rbind, lapply(names(per), function(i) cbind(id = i, per[[i]])))
  comp <- aggregate(a ~ year, wide, function(z) c(m = mean(z), n = length(z)))
  comp <- data.frame(year = comp$year, y = comp$a[, "m"], nst = comp$a[, "n"])
  list(comp = comp[comp$nst >= minst, ], per = per)
}
# DJF-/JJA-Variante: Dezember wird dem folgenden Jahr zugeschlagen
shift_dec <- function(file) { L <- read.csv(file); i <- L$month == 12; L$year[i] <- L$year[i] + 1; L }

# CET (HadCET), Monatswerte; fehlende Werte -99.9
cet <- read.table("data/meantemp_monthly_totals.txt", skip = 5, header = FALSE, fill = TRUE)
cet <- cet[!is.na(suppressWarnings(as.numeric(cet[[1]]))), 1:13]
names(cet) <- c("year", 1:12)
cetL <- do.call(rbind, lapply(1:12, function(m) data.frame(year = cet$year, month = m, t = cet[[as.character(m)]])))
cetL <- cetL[cetL$t > -90, ]
cetA <- annual(anomalies(cetL)); names(cetA) <- c("year", "y")

# ---- Test-Bausteine ---------------------------------------------------------------------------------------
per <- 40:120
d1 <- function(D, nsim = 1000) {
  y <- (D$y - mean(D$y)) / sd(D$y)
  s <- sin_scan(y, D$year, per, 1); j <- which.max(s$dAIC)
  nl <- null_scan(y, D$year, per, 1, nsim = nsim)
  data.frame(from = min(D$year), to = max(D$year), n = nrow(D), best_P = s$period[j], amp_sd = round(s$amp[j], 2),
      dAIC = round(s$dAIC[j], 1), null95 = round(quantile(nl$best, .95), 1), p = mean(nl$best >= s$dAIC[j]))
}
present <- function(r) r$best_P >= 65 & r$best_P <= 90 & r$p < 0.05
# D2: feste Periode und feste Phase, Statistik |c| (AR(1)-Vorweissung wie in sin_scan)
fixed_c <- function(y, t) {
  n <- length(y); tt <- (t - mean(t)) / (diff(range(t)) / 2)
  Xt <- cbind(1, tt); r0 <- resid(lm.fit(Xt, y)); phi <- sum(r0[-1] * r0[-n]) / sum(r0^2)
  pw <- function(M) rbind(M[1, , drop = FALSE] * sqrt(1 - phi^2), M[-1, , drop = FALSE] - phi * M[-n, , drop = FALSE])
  S <- cbind(cos(2 * pi * (t - tstar) / P0))
  f <- lm.fit(cbind(pw(Xt), pw(S)), pw(matrix(y)))
  cf <- f$coefficients[3]
  list(c = cf, phi = phi)
}
d2 <- function(D, nsim = 5000) {
  y <- (D$y - mean(D$y)) / sd(D$y); t <- D$year; n <- length(y)
  obs <- fixed_c(y, t)
  tt <- (t - mean(t)) / (diff(range(t)) / 2); Xt <- cbind(1, tt); fit <- lm.fit(Xt, y); r <- resid(fit)
  phi <- sum(r[-1] * r[-n]) / sum(r^2); sdi <- sd(r) * sqrt(1 - phi^2)
  nullc <- numeric(nsim)
  for (i in 1:nsim) { ys <- fitted(lm(y ~ tt)) + as.numeric(stats::filter(rnorm(n + 100, 0, sdi), phi, method = "recursive"))[-(1:100)]; nullc[i] <- abs(fixed_c(ys, t)$c) }
  data.frame(from = min(t), to = max(t), n = n, c_sd = round(obs$c, 3), sign = ifelse(obs$c > 0, "warm at Alf max", "cold at Alf max"), p = mean(nullc >= abs(obs$c)))
}

# ---- Hauptanalyse: R (Komposit qcu) und C (CET) ------------------------------------------------------------------
Rb <- build_composite("out/01_qcu_long.csv"); R <- Rb$comp
cat("Komposit R:", range(R$year), " n =", nrow(R), " Stationen pro Jahr: min", min(R$nst), "max", max(R$nst), "\n")
mid <- function(D) floor(mean(range(D$year)))
run1 <- function(D, label, nsim = 1000) {
  full <- d1(D, nsim); h1 <- d1(D[D$year <= mid(D), ], nsim); h2 <- d1(D[D$year > mid(D), ], nsim)
  out <- rbind(full, h1, h2); out$label <- c(paste(label, "full"), "half 1", "half 2"); out$ok <- present(out); out
}
D1R <- run1(R, "R"); D1C <- run1(cetA, "C")
cat("\n== D1 R (qcu Komposit) ==\n"); print(D1R, row.names = FALSE)
cat("D1 R:", if (D1R$ok[1] && any(D1R$ok[2:3])) "PRESENT" else "NOT present", "\n")
cat("\n== D1 C (CET) ==\n"); print(D1C, row.names = FALSE)
cat("D1 C:", if (D1C$ok[1] && any(D1C$ok[2:3])) "PRESENT" else "NOT present", "\n")
D2R <- d2(R); D2C <- d2(cetA)
cat("\n== D2 R (feste Phase, 75,8 Jahre) ==\n"); print(D2R, row.names = FALSE)
cat("\n== D2 C ==\n"); print(D2C, row.names = FALSE)
cat("\n== D3 Holm (D1 R voll, D2 R) ==\n"); print(round(p.adjust(c(D1_R = D1R$p[1], D2_R = D2R$p), "holm"), 4))

# ---- Sensitivitaet (ohne Regel; nsim 300 fuer D1) ----------------------------------------------------------------------
cat("\n== Sensitivitaet ==\n")
Rf <- build_composite("out/01_qcf_long.csv")$comp
S <- list(
  d1(Rf, 300) |> cbind(what = "R homogenisiert (qcf), D1"),
  cbind(d2(Rf, 2000), what = "R qcf, D2"),
  d1(build_composite({f <- "out/01_djf.csv"; write.csv(shift_dec("out/01_qcu_long.csv"), f, row.names = FALSE); f}, c(12, 1, 2), 2)$comp, 300) |> cbind(what = "R DJF, D1"),
  d1(build_composite({f <- "out/01_jja.csv"; write.csv(read.csv("out/01_qcu_long.csv"), f, row.names = FALSE); f}, 6:8, 2)$comp, 300) |> cbind(what = "R JJA, D1"),
  d1(R[R$year <= min(R$year) + 249, ], 300) |> cbind(what = "R first 250 yr, D1"),
  d1(R[R$year >= max(R$year) - 249, ], 300) |> cbind(what = "R last 250 yr, D1"))
for (x in S) print(x, row.names = FALSE)
# Stationen einzeln: beste Periode im Bereich 65-90?
single <- do.call(rbind, lapply(names(Rb$per), function(i) { D <- Rb$per[[i]]; names(D) <- c("year", "y"); s <- sin_scan((D$y - mean(D$y)) / sd(D$y), D$year, per, 1); j <- which.max(s$dAIC)
  data.frame(id = i, n = nrow(D), best_P = s$period[j], dAIC = round(s$dAIC[j], 1)) }))
single$in65_90 <- single$best_P >= 65 & single$best_P <= 90
cat("\nEinzelstationen: beste Periode (40-120 Jahre), davon in 65-90:", sum(single$in65_90), "von", nrow(single), "\n"); print(single, row.names = FALSE)

write.csv(rbind(D1R, D1C), "out/10_D1.csv", row.names = FALSE); write.csv(rbind(cbind(D2R, s = "R"), cbind(D2C, s = "C")), "out/10_D2.csv", row.names = FALSE)
write.csv(R, "out/10_composite_R.csv", row.names = FALSE); write.csv(cetA, "out/10_CET_annual.csv", row.names = FALSE)
