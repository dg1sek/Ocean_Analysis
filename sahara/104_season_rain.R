# 104_season_rain.R -- Q7 of PREREG_sahara.md Addition 3 (+ amendment): rain-season onset/cessation from daily CHIRPS 0.25 deg, 1981-2025.
# Data: IRI Data Library copy of CHIRPS v2p0 daily-improved 0p25, files data/daily/chirps_d_YYYY.nc (variable prcp, dims X,Y,T). Run: Rscript 104_season_rain.R
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript sahara/104_season_rain.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   data/daily/chirps_d_YYYY.nc (täglicher CHIRPS-Regen, 45 Dateien; Ordner per DAILY_DIR änderbar)
# Erzeugt: out/q7_season_box.csv; out/q7_trends.csv; out/q7_cells.rds; out/q7_log.txt
# Vorher auszuführen: nichts (läuft allein), muss aber VOR 106 laufen
# ------------------------------------------------------------------------------------
suppressMessages({
  library(ncdf4)
  library(parallel)
})
set.seed(2026)
D <- Sys.getenv("DAILY_DIR", here::here("sahara", "data", "daily"))
yrs <- 1981:2025
ar1 <- function(x) {
  x <- x - mean(x)
  sum(x[-1]*x[-length(x)])/sum(x^2)
}
trend_ci <- function(y, yr, lev = .983) {
  f <- lm(y ~ yr)
  r <- resid(f)
  phi <- max(0, ar1(r))
  n <- length(y)
  ne <- max(3, n*(1 - phi)/(1 + phi))
  b <- coef(summary(f))[2, 1:2]
  tq <- qt(1 - (1 - lev)/2, ne - 2)
  c(slope = b[[1]], lo = b[[1]] - tq*b[[2]]*sqrt(n/ne), hi = b[[1]] + tq*b[[2]]*sqrt(n/ne),
      phi = phi, n_eff = ne)
}
rd <- function(Y) {
  nc <- nc_open(file.path(D, sprintf("chirps_d_%d.nc", Y)))
  P <- ncvar_get(nc, "prcp")
  x <- ncvar_get(nc, "X")
  y <- ncvar_get(nc, "Y")
  nc_close(nc)
  list(P = P, x = x, y = y)
}
DATA <- lapply(yrs, rd)   # read sequentially (the netCDF library is not fork-safe)
one_year <- function(Y) {
  dd <- DATA[[match(Y, yrs)]]
  P <- dd$P
  x <- dd$x
  y <- dd$y
  P[P < 0] <- NA
  nd <- dim(P)[3]
  d0 <- as.integer(as.Date(sprintf("%d-05-01", Y)) - as.Date(sprintf("%d-01-01", Y))) + 1
  s1 <- as.integer(as.Date(sprintf("%d-09-01", Y)) - as.Date(sprintf("%d-01-01", Y))) + 1
  d31 <- as.integer(as.Date(sprintf("%d-10-31", Y)) - as.Date(sprintf("%d-01-01", Y))) + 1
  j0 <- d0
  j1 <- as.integer(as.Date(sprintf("%d-09-30", Y)) - as.Date(sprintf("%d-01-01", Y))) + 1
  j6 <- as.integer(as.Date(sprintf("%d-06-01", Y)) - as.Date(sprintf("%d-01-01", Y))) + 1
  nx <- dim(P)[1]
  ny <- dim(P)[2]
  out <- array(NA_real_, c(nx, ny, 6)) # onset, cessation, cessation_flag, d10, d90, jjas
  for (i in 1:nx) for (j in 1:ny) {
    r <- P[i, j, ]
    if (anyNA(r)) next
    out[i, j, 6] <- sum(r[j6:j1])
    dry <- r < 1
    dr <- numeric(nd + 1)
    for (k in nd:1) dr[k] <- if (dry[k]) dr[k + 1] + 1 else 0
    r3 <- c(r[1:(nd - 2)] + r[2:(nd - 1)] + r[3:nd], rep(NA, 2))
    on <- NA
    for (d in d0:(s1 - 1)) if (!is.na(r3[d]) && r3[d] >= 20 && d + 20 <= nd && !any(dr[(d + 1):(d + 20)] >= 7)) {
      on <- d
      break
    }
    ce <- NA
    flag <- 0
    for (d in s1:nd) if (dr[d] >= 20) {
      ce <- d
      break
    }
    if (is.na(ce)) {
      ce <- nd
      flag <- 1
    }
    out[i, j, 1] <- on
    out[i, j, 2] <- ce
    out[i, j, 3] <- flag
    cs <- cumsum(r[d0:d31])
    if (cs[length(cs)] > 0) {
      out[i, j, 4] <- d0 - 1 + which(cs >= .1*cs[length(cs)])[1]
      out[i, j, 5] <- d0 - 1 + which(cs >= .9*cs[length(cs)])[1]
    }
  }
  list(x = x, y = y, out = out)
}
R <- mclapply(yrs, one_year, mc.cores = 7, mc.preschedule = FALSE)
x <- R[[1]]$x
y <- R[[1]]$y
A <- array(NA_real_, c(length(x), length(y), 6, length(yrs)))
for (k in seq_along(yrs)) A[, , , k] <- R[[k]]$out
jj <- apply(A[, , 6, ], c(1, 2), mean)
yy <- matrix(y[col(jj)], nrow(jj))
valid <- jj >= 150 & yy >= 10 & yy <= 18
valid[is.na(valid)] <- FALSE
cat("valid cells (mean JJAS >= 150 mm, 10-18N):", sum(valid, na.rm = TRUE), "of", length(valid), "\n")
w <- cos(y*pi/180)
sink(here::here("sahara", "out", "q7_log.txt"), split = TRUE)
bx <- function(v) sapply(seq_along(yrs), function(k) {
  m <- A[, , v, k]
  ok <- valid & !is.na(m)
  if (mean(ok[valid]) < .8) return(NA)
  weighted.mean(m[ok], w[col(m)][ok])
})
B <- data.frame(year = yrs, onset = bx(1), cessation = bx(2), d10 = bx(4), d90 = bx(5),
    cess_flag_share = sapply(seq_along(yrs), function(k) mean(A[, , 3, k][valid], na.rm = TRUE)),
    onset_valid_share = sapply(seq_along(yrs), function(k) mean(!is.na(A[, , 1, k][valid]))))
B$length <- B$cessation - B$onset
B$d90_d10 <- B$d90 - B$d10
res <- NULL
for (v in c("onset", "cessation", "length", "d10", "d90", "d90_d10")) {
  z <- B[[v]]
  ok <- !is.na(z)
  ci <- trend_ci(z[ok], yrs[ok])
  res <- rbind(res, data.frame(measure = v, mean_doy_or_days = round(mean(z, na.rm = TRUE), 1),
      slope_days_per_decade = round(10*ci["slope"], 2), lo98.3 = round(10*ci["lo"], 2),
      hi98.3 = round(10*ci["hi"], 2), phi = round(ci["phi"], 2), n_eff = round(ci["n_eff"], 1),
      excludes0 = ci["lo"] > 0 | ci["hi"] < 0))
}
cat("\nQ7 Sahel box 10-18N, daily CHIRPS, 1981-2025: trends (days per decade, Bonferroni 98.3 % interval for onset/cessation/length)\n")
print(res, row.names = FALSE)
cat("\nBox series:\n")
print(round(B, 1), row.names = FALSE)
cat("\nshare of cell-years with cessation flag (no 20-day dry run before 31 Dec):",
    round(mean(B$cess_flag_share), 3), " onset not found:", round(1 - mean(B$onset_valid_share), 3), "\n")
sink()
write.csv(B, here::here("sahara", "out", "q7_season_box.csv"), row.names = FALSE)
write.csv(res, here::here("sahara", "out", "q7_trends.csv"), row.names = FALSE)
saveRDS(list(x = x, y = y, yrs = yrs, onset = A[, , 1, ], cess = A[, , 2, ], valid = valid),
    here::here("sahara", "out", "q7_cells.rds"))
