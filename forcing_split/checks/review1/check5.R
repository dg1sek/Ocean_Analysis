# Reviewer check 5: which K-profile fits sit on parameter bounds (nu, t0), and the consistent-count K set (read-only)
setwd(".")  # Arbeitsordner = forcing_split
src <- readLines("10_forcing_split.R")
eval(parse(text = src[3:24]))
d <- Y$y1; t <- d$year; y <- d$y
fl <- fit_logistisch(t, y); b_fest <- coef(fl)[["B"]]; fr <- fit_richards_b_fest(t, y, b_fest, coef(fl)); kr <- coef(fr)
grid <- exp(seq(log(0.2), log(8), length.out = 25))
rows <- lapply(grid, function(K) {
  f <- tryCatch(nlsLM(y ~ A + (K - A) / (1 + nu * exp(-b_fest * (t - t0)))^(1 / nu), data = data.frame(t = t, y = y, b_fest = b_fest, K = K), start = list(A = kr[["A"]], nu = kr[["nu"]], t0 = kr[["t0"]]),
      lower = c(A = -3, nu = 0.05, t0 = min(t)), upper = c(A = 1, nu = 10, t0 = max(t) + 50), control = anpassung_kontrolle()), error = function(e) NULL)
  if (is.null(f)) return(data.frame(K = K, aic_consistent = NA, nu = NA, nu_at_bound = NA, t0 = NA))
  cf <- coef(f); data.frame(K = round(K,3), aic_consistent = round(aic_nls(resid(f), 3), 2), nu = round(cf[["nu"]],3), nu_at_bound = abs(cf[["nu"]] - 0.05) < 1e-3, t0 = round(cf[["t0"]],1)) })
out <- do.call(rbind, rows)
aic3c <- aic_nls(resid(fr), 4)
out$d_consistent <- round(out$aic_consistent - min(c(out$aic_consistent, aic3c)), 2)
print(out, row.names = FALSE)
cat("free fit consistent AIC (p=4):", round(aic3c, 2), " free nu", round(kr[["nu"]],3), "\n")
