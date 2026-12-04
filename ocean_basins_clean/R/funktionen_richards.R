# funktionen_richards.R -- logistische Kurve, Richards-Kurve (b fest) und Richards + Harmonische.
# Inhalt identisch mit Alfs Funktionen in Richards_75.8harmonic.R; nur Namen/Struktur geaendert.
# Einstellungen der nichtlinearen Anpassung (maximal 500 Schritte; streng = engere Abbruchgrenzen).
anpassung_kontrolle <- function(streng = FALSE) {
  if (streng) minpack.lm::nls.lm.control(maxiter = 500, ftol = 1e-8,
      ptol = 1e-8) else minpack.lm::nls.lm.control(maxiter = 500)
}
# Logistische S-Kurve: A = Anfangswert, K = Endwert, B = Steilheit, t0 = Zeitpunkt der Mitte.
fit_logistisch <- function(zeit, wert) {
  minpack.lm::nlsLM(y ~ A + (K - A) / (1 + exp(-B * (t - t0))),
      data = data.frame(t = zeit, y = wert),
      start = list(A = min(wert, na.rm = TRUE), K = max(wert, na.rm = TRUE) + 0.5, B = 0.10,
          t0 = stats::median(zeit, na.rm = TRUE)),
      control = anpassung_kontrolle())
}
# Richards-Kurve (S-Kurve mit Formparameter nu) mit fest vorgegebener Steilheit. Die Schranken
# (lower/upper) halten die Parameter in sinnvollen Bereichen.
fit_richards_b_fest <- function(zeit, wert, b_fest, start) {
  minpack.lm::nlsLM(y ~ A + (K - A) / (1 + nu * exp(-b_fest * (t - t0)))^(1 / nu),
      data = data.frame(t = zeit, y = wert, b_fest = b_fest),
      start = list(A = start[["A"]], K = start[["K"]], nu = 1.0, t0 = start[["t0"]]),
      lower = c(A = -3, K = 0.2, nu = 0.05, t0 = min(zeit, na.rm = TRUE)),
      upper = c(A =  1, K = 8.0, nu = 10.0, t0 = max(zeit, na.rm = TRUE) + 50),
      control = anpassung_kontrolle())
}
# Richards-Kurve plus Sinus mit der Periode "periode" (alpha und beta sind Kosinus- und
# Sinus-Anteil).
fit_richards_harmonisch <- function(zeit, wert, b_fest, start, periode) {
  w <- 2 * pi / periode
  minpack.lm::nlsLM(y ~ A + (K - A) / (1 + nu * exp(-b_fest * (t - t0)))^(1 / nu) + alpha * c_wt + beta * s_wt,
      data = data.frame(t = zeit, y = wert, b_fest = b_fest, c_wt = cos(w * zeit), s_wt = sin(w * zeit)),
      start = list(A = start[["A"]], K = start[["K"]], nu = start[["nu"]], t0 = start[["t0"]],
          alpha = 0.02, beta = 0.02),
      lower = c(A = -3, K = 0.2, nu = 0.05, t0 = min(zeit, na.rm = TRUE), alpha = -2, beta = -2),
      upper = c(A =  1, K = 8.0, nu = 10.0, t0 = max(zeit, na.rm = TRUE) + 50, alpha = 2, beta = 2),
      control = anpassung_kontrolle(streng = TRUE))
}
# Kennzahlen einer Anpassung als Zeile; bei misslungener Anpassung eine NA-Zeile.
fit_zusammenfassung <- function(fit, periode) {
  if (is.null(fit)) return(tibble::tibble(periode_jahre = periode, konvergiert = FALSE,
      rss = NA_real_, sigma = NA_real_, amplitude = NA_real_, K = NA_real_, t0 = NA_real_))
  k <- stats::coef(fit)
  tibble::tibble(periode_jahre = periode, konvergiert = TRUE, rss = sum(stats::residuals(fit)^2),
      sigma = summary(fit)$sigma,
      amplitude = sqrt(k[["alpha"]]^2 + k[["beta"]]^2), K = k[["K"]], t0 = k[["t0"]])
}
# Eine Anpassung je Periode. purrr::map geht die Perioden der Reihe nach durch, list_rbind klebt die
# Zeilen zusammen.
scan_perioden <- function(zeit, wert, b_fest, start, perioden) {
  # Eine Anpassung je Periode; nicht konvergierte Anpassungen werden als NA-Zeile gefuehrt
  purrr::map(perioden, function(p) {
    fit <- tryCatch(fit_richards_harmonisch(zeit, wert, b_fest, start, p), error = function(e) NULL)
    fit_zusammenfassung(fit, p)
  }) |> purrr::list_rbind()
}
