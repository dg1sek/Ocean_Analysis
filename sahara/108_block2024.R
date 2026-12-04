# 108_block2024.R -- Q10 of PREREG_sahara.md Addition 5 (fine NDVI grid for the Sep-2024 rain block). Run: Rscript 108_block2024.R (from sahara/)
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript sahara/108_block2024.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   data/chirps_sahara.nc; data/ndvi/sahara-ndvi-block2024-MOD13A3-061-results.csv
# Erzeugt: out/q10_log.txt; out/q10c_control_years.csv; out/q10_results.rds
# Vorher auszuführen: nichts (läuft allein)
# ------------------------------------------------------------------------------------
# Schutzzeile: Feines NDVI-Gitter des Regenblocks muss in sahara/data/ndvi liegen (nur im privaten
# Repo).
for (f in c("data/ndvi/sahara-ndvi-block2024-MOD13A3-061-results.csv")) if (!file.exists(here::here("sahara", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "data/ndvi/sahara-ndvi-block2024-MOD13A3-061-results.csv" = "NDVI-Datei aus dem privaten Repo (daten/) nach data/ndvi/ kopieren"))
suppressMessages(library(ncdf4))
set.seed(2026)
# Q10: Hat die Vegetation auf den außergewöhnlichen Regen vom September 2024 reagiert? NDVI-Punkte
# im Gebiet des Regenblocks, Füllwerte entfernt.
d <- read.csv(here::here("sahara", "data", "ndvi", "sahara-ndvi-block2024-MOD13A3-061-results.csv"), check.names = FALSE)
d$ndvi <- d[["MOD13A3_061__1_km_monthly_NDVI"]]
d$ndvi[d$ndvi <= -0.2] <- NA
d$year <- as.integer(substr(d$Date, 1, 4))
d$mon <- as.integer(substr(d$Date, 6, 7))
d <- d[, c("ID", "Latitude", "Longitude", "year", "mon", "ndvi")]
# Ausgaben auch in q10_log.txt.
sink(here::here("sahara", "out", "q10_log.txt"), split = TRUE)
cat("rows", nrow(d), "(expected 90625); points", length(unique(d$ID)), "; fill/missing",
    sum(is.na(d$ndvi)), "\n")
pts <- unique(d[, c("ID", "Latitude", "Longitude")])
rownames(pts) <- pts$ID
# CHIRPS: block definition (Sep rain > cell mean annual total 1981-2023)
# Blockdefinition aus CHIRPS: Zellen, in denen der September-Regen 2024 größer war als die mittlere
# Jahressumme 1981-2023.
nc <- nc_open(here::here("sahara", "data", "chirps_sahara.nc"))
P <- ncvar_get(nc, "precip")
lon <- nc$dim$longitude$vals
la <- nc$dim$latitude$vals
tm <- as.POSIXct(nc$dim$time$vals, origin = "1970-01-01", tz = "UTC")
nc_close(nc)
P[P < 0] <- NA
cy <- as.integer(format(tm, "%Y"))
cm <- as.integer(format(tm, "%m"))
il <- sapply(pts$Longitude, function(x) which.min(abs(lon - x)))
ia <- sapply(pts$Latitude, function(x) which.min(abs(la - x)))
cell <- function(arr) mapply(function(i, j) arr[i, j], il, ia)
annual <- sapply(1981:2023, function(y) {
  s <- apply(P[, , cy == y, drop = FALSE], c(1, 2), sum)
  cell(s)
})
mean_annual <- rowMeans(annual, na.rm = TRUE)
sepY <- function(y) cell(P[, , cy == y & cm == 9, drop = FALSE][, , 1])
# Verhältnis September 2024 zur mittleren Jahressumme; Verhältnis über 1 = Zelle gehört zum Block.
rat24 <- sepY(2024)/mean_annual
block <- !is.na(rat24) & rat24 > 1
names(block) <- pts$ID
cat(sprintf("CHIRPS Sep 2024 / mean annual: points with ratio > 1 (block): %d of %d; max ratio %.2f; block spans lat %.2f-%.2f, lon %.2f-%.2f\n",
    sum(block), nrow(pts), max(rat24, na.rm = TRUE), min(pts$Latitude[block]),
    max(pts$Latitude[block]), min(pts$Longitude[block]), max(pts$Longitude[block])))
# NDVI array point x year x month
mons <- 9:12
yrs <- 2001:2025
# NDVI-Feld Punkt mal Jahr mal Monat (September bis Dezember).
Z <- array(NA_real_, c(nrow(pts), length(yrs), length(mons)), dimnames = list(pts$ID, yrs, mons))
for (m in mons) {
  s <- d[d$mon == m, ]
  Z[cbind(match(s$ID, pts$ID), match(s$year, yrs), match(m, mons))] <- s$ndvi
}
# z-Wert eines Zieljahres: wie viele Standardabweichungen liegt der NDVI über dem Mittel der
# Basisjahre? Nur für Punkte mit genügend Basiswerten.
zscore <- function(target, base_years) {
  out <- array(NA_real_, c(nrow(pts), length(mons)),
      dimnames = list(pts$ID, mons))
  gain <- out
  for (k in seq_along(mons)) {
    B <- Z[, as.character(base_years), k, drop = FALSE][, , 1]
    nb <- rowSums(!is.na(B))
    mu <- rowMeans(B, na.rm = TRUE)
    sdv <- apply(B, 1, sd, na.rm = TRUE)
    x <- Z[, as.character(target), k]
    ok <- nb >= .78*length(base_years) & !is.na(x) & sdv > 0
    out[ok, k] <- (x[ok] - mu[ok])/sdv[ok]
    gain[ok, k] <- x[ok] - mu[ok]
  }
  list(z = out, gain = gain)
}
# Antwort je Punkt = größter z-Wert in Oktober bis Dezember.
resp <- function(zz, cols = c("10", "11", "12")) {
  zm <- zz$z[, cols, drop = FALSE]
  gm <- zz$gain[, cols, drop = FALSE]
  ok <- rowSums(!is.na(zm)) > 0
  zmax <- rep(NA_real_, nrow(zm))
  gmax <- zmax
  zmax[ok] <- apply(zm[ok, , drop = FALSE], 1, max, na.rm = TRUE)
  gmax[ok] <- apply(gm[ok, , drop = FALSE], 1, max, na.rm = TRUE)
  list(z = zmax, gain = gmax)
}
# Bootstrap in 1-Grad-Kacheln: Nachbarpunkte sind nicht unabhängig, daher werden ganze Kacheln neu
# gezogen.
tile <- paste(floor(pts$Latitude), floor(pts$Longitude))
names(tile) <- pts$ID
diffboot <- function(z, blk, B = 2000) {
  ut <- unique(tile)
  dd <- replicate(B, {
    s <- sample(ut, length(ut), TRUE)
    idx <- unlist(lapply(s, function(t) which(tile == t)))
    b <- blk[idx]
    zz <- z[idx]
    if (sum(b & !is.na(zz)) < 3 || sum(!b & !is.na(zz)) < 3) NA else mean(zz[b],
        na.rm = TRUE) - mean(zz[!b], na.rm = TRUE)
  })
  quantile(dd, c(.025, .975), na.rm = TRUE)
}
# Q10a: 2024. Anteil der Punkte mit z über 2 (im Block und außerhalb), mittlerer Unterschied mit
# Intervall, Zuwachs des NDVI. Urteil nach der Vorabregel: "Antwort gesehen", nur wenn Intervall
# über 0, Anteil mindestens 20 % und Zuwachs mindestens 0,02.
z24 <- zscore(2024, 2001:2023)
r24 <- resp(z24)
cat("\n=== Q10a: 2024, response = max z over Oct-Dec ===\n")
ok <- !is.na(r24$z)
b <- block & ok
o <- !block & ok
cat(sprintf("valid points: block %d, outside %d\n", sum(b), sum(o)))
sh_b <- mean(r24$z[b] > 2)
sh_o <- mean(r24$z[o] > 2)
dm <- mean(r24$z[b]) - mean(r24$z[o])
ci <- diffboot(r24$z, block)
gb <- mean(r24$gain[b])
cat(sprintf("(i) share z > 2: block %.1f %% vs outside %.1f %%; mean z block %.2f vs outside %.2f\n(ii) difference of mean z (block - outside) = %.2f, 95%% tile-bootstrap interval [%.2f, %.2f]\n(iii) mean absolute gain of the Oct-Dec maximum over the same-month baseline in the block: %.4f NDVI (baseline level of block points %.3f)\n",
    100*sh_b, 100*sh_o, mean(r24$z[b]), mean(r24$z[o]), dm, ci[1], ci[2], gb,
    mean(rowMeans(Z[b, as.character(2001:2023), "10"], na.rm = TRUE))))
verdict <- if (ci[1] > 0 && sh_b >= .2 && gb >= .02) "response seen" else if (ci[1] > 0) "weak/small response" else "not seen"
cat("Q10a verdict by the stated rule:", verdict, "\n")
# Q10b: z-Wert je Monat 2024, im Block und außerhalb.
cat("\n=== Q10b: block-mean z by month 2024 (outside in brackets) ===\n")
for (k in seq_along(mons)) {
  zk <- z24$z[, k]
  cat(sprintf("month %2d: block %.2f (n %d), outside %.2f (n %d); mean gain block %.4f\n", mons[k],
      mean(zk[block], na.rm = TRUE), sum(!is.na(zk[block])), mean(zk[!block], na.rm = TRUE),
      sum(!is.na(zk[!block])), mean(z24$gain[block, k], na.rm = TRUE)))
}
# Q10c: Kontrolljahre. In jedem anderen Jahr 2001-2023 denselben Test mit "dem Block dieses Jahres"
# machen. Zeigt, wie oft so ein Ergebnis auch ohne besonderen Regen vorkommt.
cat("\n=== Q10c: control years (leave-one-year-out z; block = that year's Sep rain > mean annual total) ===\n")
ctl <- NULL
for (y in 2001:2023) {
  rt <- sepY(y)/mean_annual
  bl <- !is.na(rt) & rt > 1
  zz <- zscore(y, setdiff(2001:2023, y))
  rr <- resp(zz)
  ok <- !is.na(rr$z)
  nb <- sum(bl & ok)
  if (nb >= 1) ctl <- rbind(ctl,
      data.frame(year = y, n_block = nb, share_z2_block = round(mean(rr$z[bl & ok] > 2), 3),
          mean_z_block = round(mean(rr$z[bl & ok]), 2),
          mean_z_outside = round(mean(rr$z[!bl & ok]), 2),
          diff = round(mean(rr$z[bl & ok]) - mean(rr$z[!bl & ok]), 2),
          gain_block = round(mean(rr$gain[bl & ok]), 4))) else ctl <- rbind(ctl,
              data.frame(year = y, n_block = 0, share_z2_block = NA, mean_z_block = NA,
                  mean_z_outside = NA, diff = NA, gain_block = NA))
}
print(ctl, row.names = FALSE)
cat(sprintf("2024: n %d, share z>2 %.3f, diff %.2f, gain %.4f\n", sum(b), sh_b, dm, gb))
sink()
write.csv(ctl, here::here("sahara", "out", "q10c_control_years.csv"), row.names = FALSE)
saveRDS(list(z24 = z24, block = block, pts = pts), here::here("sahara", "out", "q10_results.rds"))
