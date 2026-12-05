# 10_regions.R -- PREREG_forcing_regions.md, Teil A: Trend aus dem Antrieb + Sinus in allen 12 ERSST-Regionen.
# Aufruf im Ordner forcing_regions:  Rscript 10_regions.R   (parallel ueber Regionen, rund 30-40 min)
suppressMessages(library(parallel)); source("R/forcing_lib.R")
rg <- read.csv("data/regional_monthly_ersst.csv"); regs <- c("NINO34","WPWP","SCS","SWPAC","TIND","MED","GOM","NWPAC","NPAC","NATL_SUBPOLAR","NATL_SUBTROP","REDSEA")
ann <- function(col) { d <- aggregate(rg[[col]], list(year = rg$year), function(z) c(m = mean(z), n = sum(!is.na(z)))); d <- data.frame(year = d$year, y = d$x[, "m"], n = d$x[, "n"]); d[d$n == 12 & d$year >= 1850 & d$year <= 2019, c("year", "y")] }
AR6 <- read.csv("data/ar6_AR6_ERF_1750-2019.csv"); yrsF <- AR6$year
Fs <- list(F1 = AR6$co2, F2 = AR6$co2 + AR6$ch4 + AR6$n2o + AR6$other_wmghg, F3 = AR6$total)
one <- function(i) {
  nm <- regs[i]; d <- ann(nm); res <- list(); r1save <- NULL
  for (fn in c("F1", "F2", "F3")) for (w0 in c(1850, 1880)) {
    dd <- d[d$year >= w0, ]; y <- dd$y; yrs <- dd$year; n <- length(y)
    f1 <- m1(y, yrs, Fs[[fn]]); x <- xwin(Fs[[fn]], f1$tau, yrs); sc <- scan_sin(y, yrs, x); aic1 <- f1$aic - 2
    j <- which.min(sc[, "aic"]); dAIC <- aic1 - sc[j, "aic"]
    p1 <- NA; p2 <- NA
    if (w0 == 1850 && fn %in% c("F1", "F2")) {
      set.seed(2026 + i * 10 + (fn == "F2")); s <- sqrt(f1$rss / n); nd <- numeric(1000)
      for (b in 1:1000) { e <- numeric(n); e[1] <- rnorm(1, 0, s / sqrt(1 - f1$phi^2)); for (k in 2:n) e[k] <- f1$phi * e[k-1] + rnorm(1, 0, s)
        ys <- f1$fit + e; g1 <- gls(cbind(1, x), ys); sb <- scan_sin(ys, yrs, x); nd[b] <- g1$aic - min(sb[, "aic"]) }
      p1 <- (sum(nd >= dAIC) + 1) / 1001
    }
    if (w0 == 1850 && fn == "F2") {
      r1 <- y - f1$fit; r1save <- data.frame(year = yrs, r = r1)
      am <- tryCatch(arima(r1, c(1, 0, 1), include.mean = FALSE, method = "ML"), error = function(e) NULL)
      if (!is.null(am)) { set.seed(5000 + i); ar <- coef(am)[["ar1"]]; ma <- coef(am)[["ma1"]]; sd_ <- sqrt(am$sigma2); nd2 <- numeric(500)
        for (b in 1:500) { e <- as.numeric(arima.sim(list(ar = ar, ma = ma), n = n, sd = sd_)); ys <- f1$fit + e; g1 <- gls(cbind(1, x), ys); sb <- scan_sin(ys, yrs, x); nd2[b] <- g1$aic - min(sb[, "aic"]) }
        p2 <- (sum(nd2 >= dAIC) + 1) / 501 }
    }
    res[[length(res) + 1]] <- data.frame(region = nm, forcing = fn, from = w0, n = n, tau = f1$tau, beta = round(f1$b[2], 3), best_P = sc[j, "per"], dAIC = round(dAIC, 1), p_AR1 = p1, p_ARMA11 = p2,
      amp_K = round(sqrt(sc[j, "c1"]^2 + sc[j, "c2"]^2), 3), last_max = round(tlast(sc[j, "c1"], sc[j, "c2"], sc[j, "per"]), 1))
  }
  list(res = do.call(rbind, res), r = r1save)
}
out <- mclapply(seq_along(regs), one, mc.cores = 8, mc.set.seed = FALSE)
if (any(sapply(out, function(o) inherits(o, "try-error")))) stop("ein Worker ist fehlgeschlagen")
A <- do.call(rbind, lapply(out, `[[`, "res")); write.csv(A, "out/A_regions.csv", row.names = FALSE)
cat("== Teil A: alle Regionen (Fenster 1850-2019 und 1880-2019) ==\n"); print(A, row.names = FALSE)
# Holm ueber 12 Regionen (nur Fenster 1850): N1 mit F2, N1 mit F1, N2 mit F2
a <- A[A$from == 1850, ]; hol <- data.frame(region = regs)
f2 <- a[a$forcing == "F2", ]; f1_ <- a[a$forcing == "F1", ]
hol$P_F2 <- f2$best_P; hol$dAIC_F2 <- f2$dAIC; hol$pAR1_F2 <- f2$p_AR1; hol$holm_AR1_F2 <- p.adjust(f2$p_AR1, "holm"); hol$pARMA_F2 <- f2$p_ARMA11; hol$holm_ARMA_F2 <- p.adjust(f2$p_ARMA11, "holm")
hol$P_F1 <- f1_$best_P; hol$pAR1_F1 <- f1_$p_AR1; hol$holm_AR1_F1 <- p.adjust(f1_$p_AR1, "holm")
hol$A1 <- hol$P_F2 >= 65 & hol$P_F2 <= 90 & hol$holm_AR1_F2 < .05 & hol$holm_ARMA_F2 < .05 & hol$P_F1 >= 65 & hol$P_F1 <= 90 & hol$holm_AR1_F1 < .05
hol$last_max_F2 <- f2$last_max; hol$amp_F2 <- f2$amp_K
cat("\n== A1: Holm ueber 12 Regionen (Regel: F2 Periode 65-90 und Holm < 0.05 unter AR(1) UND ARMA(1,1); F1 unter AR(1) ebenso) ==\n"); print(hol, row.names = FALSE)
write.csv(hol, "out/A1_holm.csv", row.names = FALSE)
ps <- hol[hol$A1, ]
if (nrow(ps) >= 2) { sp <- function(v) max(v) - min(v); cat(sprintf("\nA2: %d Regionen bestehen A1; Spanne letzter Maxima %.1f yr, Spanne Perioden %.1f yr -> %s\n", nrow(ps), sp(ps$last_max_F2), sp(ps$P_F2), ifelse(sp(ps$last_max_F2) <= 15 & sp(ps$P_F2) <= 15, "gemeinsame Linie", "nicht gemeinsam (regionsspezifisch)")))
} else cat(sprintf("\nA2: nur %d Region(en) bestehen A1 -> A2 nicht anwendbar\n", nrow(ps)))
# A3: Korrelation der M1-Reste (F2) mit MED
R <- lapply(out, `[[`, "r"); names(R) <- regs; med <- R[["MED"]]
cr <- data.frame(region = regs, r_with_MED = sapply(regs, function(k) { m <- merge(R[[k]], med, by = "year"); round(cor(m$r.x, m$r.y), 2) }))
cat("\nA3: Korrelation der M1-Reste mit MED\n"); print(cr, row.names = FALSE); write.csv(cr, "out/A3_resid_corr.csv", row.names = FALSE)
