# Reviewer check 3: Q4 MSE recomputation, M3 fit details at each cut-off, bounds, Modellvergleich AIC
setwd(".")  # Arbeitsordner = forcing_split
src <- readLines("10_forcing_split.R")
eval(parse(text = src[3:24]))
for (nm in c("y1","y2")) { dd <- Y[[nm]]; yy <- dd$y; yr <- dd$year
  cat("\n==", nm, "\n")
  for (cut in c(1950,1975,2000)) { tr <- yr <= cut; te <- yr > cut & yr <= min(cut+20, 2019)
    lin <- lm(yy[tr] ~ yr[tr]); mse0 <- mean((yy[te] - (coef(lin)[1] + coef(lin)[2]*yr[te]))^2)
    msef <- sapply(c("F1","F2","F3"), function(fn) { ft <- m1(yy[tr], yr[tr], Fs[[fn]]); xx <- xwin(Fs[[fn]], ft$tau, yr); mean((yy[te] - (ft$b[1] + ft$b[2]*xx[te]))^2) })
    flt <- tryCatch(fit_logistisch(yr[tr], yy[tr]), error=function(e) NULL)
    m3txt <- "M3 NA (logistic start failed)"; mse3 <- NA
    if (!is.null(flt)) { m3 <- tryCatch(fit_richards_b_fest(yr[tr], yy[tr], coef(flt)[["B"]], coef(flt)), error=function(e) NULL)
      if (!is.null(m3)) { mse3 <- mean((yy[te] - predict(m3, data.frame(t=yr[te], b_fest=coef(flt)[["B"]])))^2)
        k <- coef(m3); m3txt <- sprintf("M3 b=%.3f A=%.3f K=%.3f nu=%.3f t0=%.1f (K at lower bound: %s, nu at bound: %s) MSE=%.4f",
          coef(flt)[["B"]], k[["A"]], k[["K"]], k[["nu"]], k[["t0"]], abs(k[["K"]]-0.2)<1e-3, abs(k[["nu"]]-0.05)<1e-3, mse3) } }
    cat(sprintf("cut %d: MSE M0 %.4f  M1_F1 %.4f  M1_F2 %.4f  M1_F3 %.4f | %s\n", cut, mse0, msef[1], msef[2], msef[3], m3txt))
    cat(sprintf("   win vs M0 for M1_F2: %s; win vs M3: %s\n", msef[2] < mse0, if (is.na(mse3)) "NA" else msef[2] < mse3))
  } }
# Modellvergleich recomputation
cat("\n== AIC recheck ==\n")
for (nm in c("y1","y2")) { dd <- Y[[nm]]; yy <- dd$y; yr <- dd$year
  g0 <- gls(cbind(1, yr - mean(yr)), yy); cat(nm, "M0 aic", round(g0$aic,2), "  M1 F1/F2/F3 (incl tau)", paste(sapply(c("F1","F2","F3"), function(fn) round(m1(yy, yr, Fs[[fn]])$aic,2)), collapse=" / "), "\n") }
# Degrees of freedom check: M0 penalty uses 2 coefs; M1 uses 2 coefs + tau
