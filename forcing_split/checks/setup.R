# Third-reviewer helper: load the script's own definitions (lines 3-24 of 10_forcing_split.R), read-only, no writes in the project.
setwd(".")  # Arbeitsordner = forcing_split
src <- readLines("10_forcing_split.R")
eval(parse(text = src[3:24]), envir = globalenv())
OUT <- "checks"
# script's statistic: dAIC(M2 vs M1), tau fixed, script counting (M1 without tau, M2 +4)
stat_dAIC <- function(y, yrs, x) { g1 <- gls(cbind(1, x), y); sb <- scan_sin(y, yrs, x); j <- which.min(sb[, "aic"]); c(d = unname(g1$aic - sb[j, "aic"]), per = unname(sb[j, "per"])) }
