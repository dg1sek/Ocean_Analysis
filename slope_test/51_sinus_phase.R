# 51_sinus_phase.R -- extra check (labelled as such, after seeing 50_slope.R): where is the fitted sinusoid in its cycle now?
# ---- Reihenfolge und Dateien (Stand 2026-12-04) ----------------------------------------
# Start: Rscript slope_test/51_sinus_phase.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt),
#        oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here
#        (oder .Rproj); das Paket 'here' muss installiert sein.
# Liest:   data/regional_monthly_ersst.csv; data/global_series.csv; R/alf_tools.R
# Erzeugt: out/sinus_phase.csv
# Vorher auszuführen: keine
# ------------------------------------------------------------------------------------
# Alfs Funktionen (sin_scan).
source(here::here("slope_test", "R", "alf_tools.R"))
rg <- read.csv(here::here("slope_test", "data", "regional_monthly_ersst.csv"))
gl <- read.csv(here::here("slope_test", "data", "global_series.csv"))
# Jahresmittel, nur bis 2025 (volle Jahre).
ann <- function(df, col) {
  d <- df[df$year <= 2025, ]
  tapply(d[[col]], d$year, mean)
}   # complete years only (2026 has 10 months)
S <- list(GLOBAL = ann(gl, "ersst"), MED = ann(rg, "MED"), GOM = ann(rg, "GOM"))
# Kombinationen aus Reihe (global, MED, GOM) und Beginn (1850, 1900).
g <- expand.grid(nm = names(S), from = c(1850, 1900), stringsAsFactors = FALSE)
res <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
  nm <- g$nm[i]
  from <- g$from[i]
  y0 <- S[[nm]]
  t0 <- as.numeric(names(y0))
  k <- t0 >= from
  y <- as.numeric(y0[k])
  t <- t0[k]
  # Bester Sinus mit Periode 60-100 Jahre und dessen Periode, Phase, Amplitude.
  sc <- sin_scan(y, t, 60:100, 2)
  j <- which.max(sc$dAIC)
  P <- sc$period[j]
  ph <- sc$phase[j]
  A <- sc$amp[j]
  # Die angepasste Sinuskurve bis 2100 fortsetzen und ableiten: wo liegt sie jetzt in ihrem Zyklus?
  tt <- seq(1850, 2100, .25)
  s <- A * sin(2*pi*tt/P + ph)
  ds <- diff(s)/diff(tt)
  # Zeitpunkte der Maxima der Sinuskurve (Steigung wechselt von plus nach minus).
  mxs <- tt[which(diff(sign(ds)) < 0)]
  data.frame(series = nm, from = from, P = P, amp = round(A, 2),
      sinus_slope_2025_K_dec = round(10*ds[which.min(abs(tt-2025))], 3),
      last_maxima = paste(round(mxs[mxs < 2060 & mxs > 1900], 0), collapse = ","),
      next_max_after_2000 = round(mxs[mxs > 2000][1], 0))
}))
print(res)
# Tabelle: Steigung der Sinuskurve 2025, frühere Maxima und das nächste Maximum nach 2000.
# Achtung: Das ist eine Zusatzprüfung, die nach dem Blick auf die Ergebnisse von Skript 50 dazukam
# und so gekennzeichnet ist.
write.csv(res, here::here("slope_test", "out", "sinus_phase.csv"), row.names = FALSE)
