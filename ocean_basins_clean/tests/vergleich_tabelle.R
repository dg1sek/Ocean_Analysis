# vergleich_tabelle.R -- liest out/04_original_lauf.rds und out/01-03 und schreibt out/04_vergleich.csv (Zahl fuer Zahl).
suppressMessages({
  library(tidyverse)
  library(Rssa)
})
# Funktionen laden.
for (f in list.files(here::here("ocean_basins_clean", "R"), pattern = "\\.R$", full.names = TRUE)) source(f)
# Original-Ergebnisse (aus vergleich_original.R) und die Ergebnisse der aufgeräumten Skripte 01-03
# laden.
o <- readRDS(here::here("ocean_basins_clean", "out", "04_original_lauf.rds"))
e1 <- readRDS(here::here("ocean_basins_clean", "out", "01_anomalie_solartrend.rds"))$reihe
e2 <- readRDS(here::here("ocean_basins_clean", "out", "02_richards_harmonisch.rds"))
e3 <- readRDS(here::here("ocean_basins_clean", "out", "03_ssa_residuum.rds"))
# Größte absolute Abweichung zweier Zahlenreihen.
md <- function(a, b) max(abs(as.numeric(a) - as.numeric(b)))
ssa_a <- ssa(e2$reihe$residuum_modell, L = e3$fenster[["a"]])
paare60_aus_a <- rekonstruktion_tabelle(ssa_a,
    list(haupt = 1:2, zweit = 3:4, dritt = 10:11, viert = 14:15, fuenft = 16:17),
    e1$zeit_jahr)   # was das Original tatsaechlich tut
# Vergleichstabelle Zahl für Zahl: Original, aufgeräumte Fassung, größte Abweichung. Gespeichert in
# out/04_vergleich.csv.
tab <- tribble(~groesse, ~original, ~aufgeraeumt, ~max_abweichung,
    "Anomalie (max Abw.)", NA, NA, md(o$anomaly, e1$anomalie),
    "Solartrend (max Abw.)", NA, NA, md(o$trend.solar, e1$solartrend),
    "beste Periode (Jahre)", o$p_value, e2$beste_periode, abs(o$p_value - e2$beste_periode),
    "RSS Richards+Harmonische", o$rss, sum(e2$reihe$residuum_modell^2),
    abs(o$rss - sum(e2$reihe$residuum_modell^2)),
    "Residuum (max Abw.)", NA, NA, md(o$resds.total, e2$reihe$residuum_modell),
    "Periode haupt (Monate), Fenster N/3", o$per$main[1],
    e3$perioden_a$periode_monate[e3$perioden_a$gruppe == "haupt"][1],
    abs(o$per$main[1] - e3$perioden_a$periode_monate[e3$perioden_a$gruppe == "haupt"][1]),
    "Periode zweit (Monate), Fenster N/3", o$per$secnd[1],
    e3$perioden_a$periode_monate[e3$perioden_a$gruppe == "zweit"][1],
    abs(o$per$secnd[1] - e3$perioden_a$periode_monate[e3$perioden_a$gruppe == "zweit"][1]),
    "Komponenten 1:4 Original (aus N/3-Objekt) vs. aufgeraeumt aus N/3-Objekt", NA, NA,
    md(o$principal.comp$dom4, e3$hauptkomponenten_a),
    "Komponenten 1:4 Original vs. aufgeraeumt aus L=600-Objekt", NA, NA,
    md(o$principal.comp$dom4, e3$hauptkomponenten_b),
    "Paare 'third' (10:11) Original vs. aus N/3-Objekt neu gerechnet", NA, NA,
    md(o$Pairs60.tbl$third, paare60_aus_a$dritt),
    "Paare 'third' (10:11) Original vs. aufgeraeumt aus L=600-Objekt", NA, NA,
    md(o$Pairs60.tbl$third, e3$paare_b$dritt))
print(tab, n = 20, width = 200)
write.csv(tab, here::here("ocean_basins_clean", "out", "04_vergleich.csv"), row.names = FALSE)
cat("Streuung der Komponenten 1:4 (sd): Original", round(sd(o$principal.comp$dom4), 4),
    " aus L=600:", round(sd(e3$hauptkomponenten_b), 4), "\n")
cat("Korrelation Komponenten 1:4, Original gegen L=600-Version:",
    round(cor(o$principal.comp$dom4, e3$hauptkomponenten_b), 3), "\n")
