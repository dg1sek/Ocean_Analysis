# 20_hadsst4.R -- PREREG_forcing_regions.md, Teil B: HadSST 4.2 "actuals" (5 Grad, nicht aufgefuellt), gleiche Regionsboxen und gleicher Test wie Teil A, Fenster 1880-2019.
# Aufruf im Ordner forcing_regions NACH 10_regions.R:  Rscript 20_hadsst4.R
suppressMessages({library(parallel); library(ncdf4)}); source("R/forcing_lib.R")
had <- c("data/HadSST.4.2.0.0_actuals_median.nc", "../thermostat_test/data/HadSST.4.2.0.0_actuals_median.nc"); had <- had[file.exists(had)][1]
if (is.na(had)) stop("HadSST.4.2.0.0_actuals_median.nc fehlt: von https://www.metoffice.gov.uk/hadobs/hadsst4/data/download.html laden und nach forcing_regions/data/ legen")
if (!file.exists("out/A1_holm.csv")) stop("zuerst 10_regions.R ausfuehren (Teil A)")
REG <- data.frame(id = c("NINO34","WPWP","SCS","SWPAC","TIND","MED","GOM","NWPAC","NPAC","NATL_SUBPOLAR","NATL_SUBTROP","REDSEA"),
  lat1 = c(-5,-10,5,-25,-20,30,18,20,30,50,25,13), lat2 = c(5,10,22,-10,10,46,30,35,45,65,40,28),
  lon1 = c(190,130,105,160,50,354,262,120,150,300,280,32), lon2 = c(240,170,120,205,100,36,279,145,210,350,320,44), stringsAsFactors = FALSE)
in_box <- function(lat, lon, b) { ok_lat <- lat >= b$lat1 & lat <= b$lat2; ok_lon <- if (b$lon1 <= b$lon2) lon >= b$lon1 & lon <= b$lon2 else lon >= b$lon1 | lon <= b$lon2; ok_lat & ok_lon }
nc <- nc_open(had); lon <- ncvar_get(nc, "longitude"); lat <- ncvar_get(nc, "latitude"); tt <- ncvar_get(nc, "time"); S <- ncvar_get(nc, "tos"); nc_close(nc); S[!is.na(S) & (S < -90 | S > 60)] <- NA   # [lon, lat, time]; Fuellwert -1e30 -> NA
dts <- as.Date(tt, origin = "1850-01-01"); yr <- as.integer(format(dts, "%Y")); mo <- as.integer(format(dts, "%m"))
cell_lon <- ((rep(lon, times = length(lat)) + 360) %% 360); cell_lat <- rep(lat, each = length(lon))
S2 <- matrix(S, nrow = length(lon) * length(lat))            # Zellen x Zeit (Zellindex: lon schnell, lat langsam)
ersst <- read.csv("data/regional_monthly_ersst.csv"); AR6 <- read.csv("data/ar6_AR6_ERF_1750-2019.csv"); yrsF <- AR6$year
Fs <- list(F1 = AR6$co2, F2 = AR6$co2 + AR6$ch4 + AR6$n2o + AR6$other_wmghg)
ann_ers <- function(col) { d <- aggregate(ersst[[col]], list(year = ersst$year), function(z) c(m = mean(z), n = sum(!is.na(z)))); d <- data.frame(year = d$year, y = d$x[, "m"], n = d$x[, "n"]); d[d$n == 12 & d$year >= 1880 & d$year <= 2019, c("year", "y")] }
region_had <- function(b) {
  idx <- which(in_box(cell_lat, cell_lon, b)); keep <- c(); An <- list()
  for (c_ in idx) { v <- S2[c_, ]; ok <- TRUE; a <- rep(NA_real_, length(v))
    for (m in 1:12) { bl <- which(mo == m & yr >= 1961 & yr <= 1990 & !is.na(v)); if (length(bl) < 20) { ok <- FALSE; break }; sel <- which(mo == m); a[sel] <- v[sel] - mean(v[bl]) }
    if (ok) { keep <- c(keep, c_); An[[length(An) + 1]] <- a } }
  if (length(keep) == 0) return(list(ncell = 0, d = NULL))
  A <- do.call(rbind, An); w <- cos(cell_lat[keep] * pi / 180)
  mon <- sapply(seq_len(ncol(A)), function(k) { ok <- !is.na(A[, k]); if (sum(ok) >= 0.5 * length(keep)) sum(A[ok, k] * w[ok]) / sum(w[ok]) else NA })
  yy <- sort(unique(yr)); an <- sapply(yy, function(y_) { z <- mon[yr == y_]; if (sum(!is.na(z)) >= 10) mean(z, na.rm = TRUE) else NA })
  d <- data.frame(year = yy, y = an); d <- d[d$year >= 1880 & d$year <= 2019, ]
  list(ncell = length(keep), d = d) }
test <- function(d, i, tag) {            # gleicher Test wie Teil A, F1 und F2, Fenster wie in d
  y <- d$y; yrs <- d$year; n <- length(y); res <- list()
  for (fn in c("F1", "F2")) {
    f1 <- m1(y, yrs, Fs[[fn]]); x <- xwin(Fs[[fn]], f1$tau, yrs); sc <- scan_sin(y, yrs, x); aic1 <- f1$aic - 2; j <- which.min(sc[, "aic"]); dAIC <- aic1 - sc[j, "aic"]
    p1 <- NA; p2 <- NA
    if (tag == "HadSST4") {
      set.seed(7000 + i * 10 + (fn == "F2")); s <- sqrt(f1$rss / n); nd <- numeric(1000)
      for (b in 1:1000) { e <- numeric(n); e[1] <- rnorm(1, 0, s / sqrt(1 - f1$phi^2)); for (k in 2:n) e[k] <- f1$phi * e[k-1] + rnorm(1, 0, s); ys <- f1$fit + e; g1 <- gls(cbind(1, x), ys); sb <- scan_sin(ys, yrs, x); nd[b] <- g1$aic - min(sb[, "aic"]) }
      p1 <- (sum(nd >= dAIC) + 1) / 1001
      if (fn == "F2") { r1 <- y - f1$fit; am <- tryCatch(arima(r1, c(1, 0, 1), include.mean = FALSE, method = "ML"), error = function(e) NULL)
        if (!is.null(am)) { set.seed(9000 + i); nd2 <- numeric(500); for (b in 1:500) { e <- as.numeric(arima.sim(list(ar = coef(am)[["ar1"]], ma = coef(am)[["ma1"]]), n = n, sd = sqrt(am$sigma2))); ys <- f1$fit + e; g1 <- gls(cbind(1, x), ys); sb <- scan_sin(ys, yrs, x); nd2[b] <- g1$aic - min(sb[, "aic"]) }; p2 <- (sum(nd2 >= dAIC) + 1) / 501 } }
    }
    res[[fn]] <- data.frame(region = REG$id[i], source = tag, forcing = fn, n_years = n, tau = f1$tau, best_P = sc[j, "per"], dAIC = round(dAIC, 1), p_AR1 = p1, p_ARMA11 = p2, amp_K = round(sqrt(sc[j, "c1"]^2 + sc[j, "c2"]^2), 3), last_max = round(tlast(sc[j, "c1"], sc[j, "c2"], sc[j, "per"]), 1)) }
  do.call(rbind, res) }
one <- function(i) {
  h <- region_had(REG[i, ]); elig <- FALSE; why <- ""
  if (h$ncell < 3) why <- sprintf("nur %d Zellen", h$ncell) else {
    ok <- !is.na(h$d$y); frac <- mean(ok); first_last <- ok[1] && ok[length(ok)]
    elig <- frac >= 0.9 && first_last; why <- sprintf("%d Zellen, gueltige Jahre %.0f %%, Anfang/Ende gueltig: %s", h$ncell, 100 * frac, first_last) }
  info <- data.frame(region = REG$id[i], ncell = h$ncell, eligible = elig, detail = why, stringsAsFactors = FALSE)
  if (!elig) return(list(info = info, res = NULL))
  dh <- h$d[!is.na(h$d$y), ]; de <- ann_ers(REG$id[i])
  list(info = info, res = rbind(test(dh, i, "HadSST4"), test(de, i, "ERSST_1880")))
}
out <- mclapply(seq_len(nrow(REG)), one, mc.cores = 8, mc.set.seed = FALSE)
info <- do.call(rbind, lapply(out, `[[`, "info")); cat("== Eignung der Regionen in HadSST4 ==\n"); print(info, row.names = FALSE); write.csv(info, "out/B_eligibility.csv", row.names = FALSE)
R <- do.call(rbind, lapply(out, `[[`, "res")); if (!is.null(R)) { cat("\n== Teil B: HadSST4 und ERSST im gleichen Fenster 1880-2019 ==\n"); print(R, row.names = FALSE); write.csv(R, "out/B_hadsst4.csv", row.names = FALSE) }
A1 <- read.csv("out/A1_holm.csv"); pass <- A1$region[A1$A1]
cat("\nRegionen, die A1 bestanden haben:", ifelse(length(pass) == 0, "keine", paste(pass, collapse = ", ")), "\n")
tst <- intersect(pass, info$region[info$eligible])
if (length(tst) == 0) cat("B1/B2: nicht testbar (keine Region mit A1 ist in HadSST4 geeignet)\n") else for (r in tst) {
  h <- R[R$region == r & R$source == "HadSST4" & R$forcing == "F2", ]; e <- R[R$region == r & R$source == "ERSST_1880" & R$forcing == "F2", ]; hf1 <- R[R$region == r & R$source == "HadSST4" & R$forcing == "F1", ]
  b1 <- h$best_P >= 65 & h$best_P <= 90 & h$p_AR1 < .05 & h$p_ARMA11 < .05 & hf1$best_P >= 65 & hf1$best_P <= 90 & hf1$p_AR1 < .05
  b2 <- abs(h$best_P - e$best_P) <= 8 & abs(h$last_max - e$last_max) <= 15
  cat(sprintf("%s: B1 (HadSST4 Periode %d, p AR(1) %.3f, p ARMA(1,1) %.3f; F1 Periode %d, p %.3f): %s | B2 (ERSST 1880: Periode %d, Maximum %.1f gegen HadSST4 %.1f): %s\n", r, h$best_P, h$p_AR1, h$p_ARMA11, hf1$best_P, hf1$p_AR1, ifelse(b1, "unabhaengig von der Auffuellung", "nicht erfuellt"), e$best_P, e$last_max, h$last_max, ifelse(b2, "stimmt ueberein", "weicht ab"))) }
