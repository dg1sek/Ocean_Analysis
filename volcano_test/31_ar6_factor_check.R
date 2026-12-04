# Where does "-20 W/m2 per unit stratospheric AOD" come from, and how much does it matter?  (uses data/ in this folder or the original working tree)
# ---- Reihenfolge und Dateien (Stand 2026-12-04) ----------------------------------------
# Start: Rscript volcano_test/31_ar6_factor_check.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt),
#        oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here
#        (oder .Rproj); das Paket 'here' muss installiert sein.
# Liest:   data/ar6_volcanic_erf.csv; data/ar6_volcanic_sAOD_monthly_1850-2019.csv;
#          out/volcano_onebox_fit.csv
# Erzeugt: out/volcano_gain_vs_factor.csv; out/volcano_effective_depth.csv
# Vorher auszuführen: 20_volcano_events.R
# ------------------------------------------------------------------------------------
# Schutzzeile: Skript 20 muss vorher gelaufen sein.
for (f in c("out/volcano_onebox_fit.csv")) if (!file.exists(here::here("volcano_test", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "out/volcano_onebox_fit.csv" = "zuerst 20_volcano_events.R ausführen"))
fe <- function(...) {
  p <- c(...)
  p[file.exists(p)][1]
}
# Zwei AR6-Dateien: antreibender Strahlungsanstieg durch Vulkane (ERF) und das Aerosol (sAOD) als
# Monatswerte.
E <- fe(here::here("volcano_test", "data", "ar6_volcanic_erf.csv"),
    here::here("research", "D1", "data", "ar6_volcanic_erf.csv"))
A <- fe(here::here("volcano_test", "data", "ar6_volcanic_sAOD_monthly_1850-2019.csv"),
    here::here("research", "D1", "data", "ar6_volcanic_sAOD_monthly_-50001-201912.csv"))
e <- read.csv(E)
a <- read.csv(A)
names(a) <- c("t", "aod")
a$year <- floor(a$t)
# Aerosol auf Jahresmittel bringen und mit dem Antrieb zusammenführen.
am <- aggregate(aod ~ year, a, mean)
m <- merge(e, am, by = "year")
m <- m[m$year >= 1850 & m$year <= 2019, ]
# Regression: Antrieb gegen Aerosol. Ergebnis: genau -20 W/m2 je Einheit. Der Faktor -20 ist also
# eine Annahme im AR6-Aufbau und keine eigene Messung.
f <- lm(volcanic_erf ~ aod, m)
cat(sprintf("AR6 volcanic ERF (annual) regressed on annual-mean AR6 sAOD, %d years: slope %.3f W/m2 per unit sAOD, intercept %.3f, R2 = %.6f\n",
    nrow(m), coef(f)[2], coef(f)[1], summary(f)$r.squared))
cat("-> the AR6 ERF series is exactly -20 x (sAOD - baseline): the factor is an input of the construction, not an independent measurement.\n")
# effect on our fitted gains: gain (K per unit sAOD, from out/volcano_onebox_fit.csv) divided by the assumed factor
# Wie ändert sich die Antwort der Temperatur (K je W/m2), wenn ein anderer Faktor (-13, -17, -20,
# -25) gilt? Einfach die gefundene Verstärkung durch den Faktor teilen.
B <- read.csv(fe(here::here("volcano_test", "out", "volcano_onebox_fit.csv")))
fac <- c(-13, -17, -20, -25)
t <- sapply(fac, function(k) B$gain_K_per_sAOD / k)
colnames(t) <- paste0("factor", fac)
rownames(t) <- B$series
cat("\nSST response per W/m2 (K per W/m2) for different assumed conversion factors (W/m2 per unit sAOD):\n")
print(round(t, 3))
write.csv(data.frame(series = B$series, gain_K_per_sAOD = B$gain_K_per_sAOD, round(t, 3)),
    here::here("volcano_test", "out", "volcano_gain_vs_factor.csv"), row.names = FALSE)
# ---- effective heat capacity implied by the fitted memory time and gain (one-box: tau = C x gain, gain in K per W/m2) -------------------
# C = tau / gain (J m-2 K-1); equivalent sea-water layer depth h = C / (rho cp). Compare with the 50-100 m mixed layer quoted by Alf (2026-11-23).
# Effektive Wärmekapazität aus dem Ein-Speicher-Modell: C = tau / Verstärkung. Umgerechnet in eine
# gleichwertige Meerwasserschicht (Tiefe in m) und verglichen mit den 50 bis 100 m Mischungsschicht,
# die Alf am 23.11. genannt hat.
rho_cp <- 4.1e6
sec_month <- 3.156e7 / 12
cat("\nEffective heat capacity implied by the one-box fit, as an equivalent layer of sea water (m):\n")
O <- read.csv(fe(here::here("volcano_test", "out", "volcano_onebox_fit.csv")))
res <- list()
for (k in c(-13, -17, -20, -25)) {
  g <- O$gain_K_per_sAOD / k
  h <- (O$tau_months * sec_month / g) / rho_cp
  res[[as.character(k)]] <- data.frame(series = O$series, factor = k, tau_months = O$tau_months,
      gain_K_per_Wm2 = round(g, 3), equiv_depth_m = round(h))
}
H <- do.call(rbind, res)
print(H[H$factor == -20, ], row.names = FALSE)
cat("global and warm pool for all factors:\n")
print(H[H$series %in% c("GLOBAL", "WPWP"), ], row.names = FALSE)
write.csv(H, here::here("volcano_test", "out", "volcano_effective_depth.csv"), row.names = FALSE)
