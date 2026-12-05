# Reviewer check 1: reuse the script's own helper definitions (lines 3-24 only, no loops, no file writes)
setwd(".")  # Arbeitsordner = forcing_split
src <- readLines("10_forcing_split.R")
eval(parse(text = src[3:24]))
cat("Y lengths and ranges\n")
for (nm in c("y1","y2")) cat(nm, nrow(Y[[nm]]), range(Y[[nm]]$year), "max y", round(max(Y[[nm]]$y),3), "min y", round(min(Y[[nm]]$y),3), "\n")
cat("F values 2019: F1", round(Fs$F1[length(Fs$F1)],3), "F2", round(Fs$F2[length(Fs$F2)],3), "F3", round(Fs$F3[length(Fs$F3)],3), "\n")
cat("F3 at 1750:", round(Fs$F3[1],4), " last year:", yrsF[length(yrsF)], "\n")
# Q1 reproduction, y1 F2 1850
d <- Y$y1; d <- d[d$year >= 1850,]; y <- d$y; yrs <- d$year
f1 <- m1(y, yrs, Fs$F2); x <- xwin(Fs$F2, f1$tau, yrs)
cat("M1 F2 tau", f1$tau, "beta", round(f1$b[2],4), "phi", round(f1$phi,3), "aic(with tau)", round(f1$aic,3), "\n")
sc <- scan_sin(y, yrs, x)
j <- which.min(sc[,"aic"]); cat("best per", sc[j,"per"], "script dAIC", round(f1$aic - 2 - sc[j,"aic"],3), "\n")
# consistent: tau in both models (M1 keeps its tau term), period counted in M2
cons <- (f1$aic) - (sc[j,"aic"] - 0)  # M2 in scan_sin already has +4 (tau+period); remove tau term -> +2 only
cat("consistent (tau in both, period in M2): dAIC =", round(f1$aic - (sc[j,"aic"] - 2), 3), "\n")
# tau profile for y1 F2 and y2 F2
for (nm in c("y1","y2")) { dd <- Y[[nm]]; dd <- dd[dd$year>=1850,]; yy <- dd$y; yr <- dd$year
  prof <- sapply(0:60, function(tau) { g <- gls(cbind(1, xwin(Fs$F2, tau, yr)), yy); g$aic })
  cat(nm, "tau profile (AIC without tau term) min at", which.min(prof)-1, "; values tau=0,5,10,20,30,40,60:", round(prof[c(1,6,11,21,31,41,61)] - min(prof),2), "\n") }
# Q3a point estimates
for (nm in c("y1","y2")) { dd <- Y[[nm]]; yy <- dd$y; yr <- dd$year; ff <- m1(yy, yr, Fs$F2)
  xs <- smooth(Fs$F2, ff$tau); xb <- mean(xs[yrsF %in% 1850:1900]); Fl <- Fs$F2[length(Fs$F2)]
  cat(nm, "tau", ff$tau, "beta", round(ff$b[2],3), "F2_2019", round(Fl,3), "xb", round(xb,3), "x2019", round(xs[length(xs)],3),
      "Teq", round(ff$b[2]*(Fl-xb),3), "now", round(ff$b[2]*(xs[length(xs)]-xb),3), "\n") }
