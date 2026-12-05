# Reviewer check 2: M3 free fit, K-profile exact values, Q4 NA cases (no file writes)
setwd(".")  # Arbeitsordner = forcing_split
src <- readLines("10_forcing_split.R")
eval(parse(text = src[3:24]))
d <- Y$y1; t <- d$year; y <- d$y; n <- length(y)
fl <- fit_logistisch(t, y); b_fest <- coef(fl)[["B"]]; fr <- fit_richards_b_fest(t, y, b_fest, coef(fl)); kr <- coef(fr)
print(round(kr, 4)); cat("b_fest", round(b_fest,4), "\n")
aic3_p5 <- aic_nls(resid(fr), 5); aic3_p4 <- aic_nls(resid(fr), 4)
cat("free M3: exact AIC(p=5, script)", round(aic3_p5,3), " AIC(p=4, consistent)", round(aic3_p4,3), " RSS", round(sum(resid(fr)^2),5), "\n")
prof_fit <- function(K) {
  f <- tryCatch(nlsLM(y ~ A + (K - A) / (1 + nu * exp(-b_fest * (t - t0)))^(1 / nu), data = data.frame(t = t, y = y, b_fest = b_fest, K = K), start = list(A = kr[["A"]], nu = kr[["nu"]], t0 = kr[["t0"]]),
      lower = c(A = -3, nu = 0.05, t0 = min(t)), upper = c(A = 1, nu = 10, t0 = max(t) + 50), control = anpassung_kontrolle()), error = function(e) NULL)
  f }
for (K in c(0.32, 0.5, 0.64, 0.684, 0.8, 8)) { f <- prof_fit(K); cat(sprintf("K=%.3f RSS=%.5f aic(p=4 script)=%.3f  A=%.3f nu=%.3f t0=%.2f\n", K, sum(resid(f)^2), aic_nls(resid(f),4), coef(f)[["A"]], coef(f)[["nu"]], coef(f)[["t0"]])) }
cat("data max", round(max(y),3), " fitted curve at 2019 (free K):", round(predict(fr, data.frame(t=2019, b_fest=b_fest)),3), "\n")
cat("grid step ratio:", round((8/0.2)^(1/24),4), "\n")
# Q4 NA cases
cat("\n== Q4 M3 failures ==\n")
for (nm in c("y1","y2")) { dd <- Y[[nm]]; yy <- dd$y; yr <- dd$year
  for (cut in c(1950,1975,2000)) { tr <- yr <= cut
    flt <- tryCatch(fit_logistisch(yr[tr], yy[tr]), error=function(e) {cat(nm,cut,"logistic ERROR:", conditionMessage(e), "\n"); NULL})
    if (!is.null(flt)) { m3 <- tryCatch(fit_richards_b_fest(yr[tr], yy[tr], coef(flt)[["B"]], coef(flt)), error=function(e) {cat(nm,cut,"richards ERROR:", conditionMessage(e), "\n"); NULL})
      cat(nm, cut, "logistic B", round(coef(flt)[["B"]],3), "t0", round(coef(flt)[["t0"]],1), "K", round(coef(flt)[["K"]],2), "| richards ok:", !is.null(m3), if(!is.null(m3)) paste("K", round(coef(m3)[["K"]],2), "nu", round(coef(m3)[["nu"]],2), "t0", round(coef(m3)[["t0"]],1)) else "", "\n") } } }
