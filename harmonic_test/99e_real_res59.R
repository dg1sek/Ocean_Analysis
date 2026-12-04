# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript harmonic_test/99e_real_res59.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   out/alf_chain.rds
# Erzeugt: out/ssa_vs_ml_real_res59.csv
# Vorher auszuführen: 99a_alf_chain.R
# ------------------------------------------------------------------------------------
# 99e: Dieselbe Gegenüberstellung ESPRIT gegen ML wie in 99b, aber für die Reste mit "Periode =
# Index 59" (so, wie Alfs Skript es rechnet). Schutzzeile: 99a muss vorher gelaufen sein.
for (f in c("out/alf_chain.rds")) if (!file.exists(here::here("harmonic_test", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "out/alf_chain.rds" = "zuerst 99a_alf_chain.R ausführen"))
suppressMessages({
  library(Rssa)
})
ch <- readRDS(here::here("harmonic_test", "out", "alf_chain.rds"))
t <- ch$t
L <- ch$L
# ESPRIT-Periode einer Komponentengruppe, in Jahren.
esp <- function(s, g) {
  pe <- try(parestimate(s, groups = list(g), method = "esprit"), silent = TRUE)
  if (inherits(pe, "try-error")) return(NA_real_)
  p <- pe$periods
  m <- pe$moduli
  ok <- is.finite(p) & p > 0 & p < 1e5
  if (!any(ok)) NA_real_ else p[ok][which.max(m[ok])]/12
}
# ML-Periode (Sinus-Scan 5 bis 130 Jahre) einer Reihe.
mlc <- function(y) {
  g <- seq(5, 130, by = .1)
  g[which.min(sapply(g, function(p) {
    w <- 2*pi/p
    sum(lm.fit(cbind(1, cos(w*t), sin(w*t)), y)$residuals^2)
  }))]
}
r <- ch$res59
s <- ssa(r, L = L)
# Gruppen von Komponenten (Paare, Dreiergruppen, 3-7).
grp <- list(`3:4` = 3:4, `4:5` = 4:5, `5:6` = 5:6, `6:7` = 6:7, `8:9` = 8:9, `4:6 (triple)` = 4:6,
    `3:5 (triple)` = 3:5, `5:7 (triple)` = 5:7, `3:7` = 3:7)
rc <- reconstruct(s, groups = grp)
# Je Gruppe die ESPRIT-Periode und die ML-Periode der rekonstruierten Komponente, dazu der
# Unterschied in Prozent.
out <- do.call(rbind, lapply(names(grp), function(g) data.frame(group = g, size = length(grp[[g]]),
    ESPRIT_yr = round(esp(s, grp[[g]]), 1),
    ML_on_component_yr = mlc(as.numeric(rc[[g]])))))
out$diff_pct <- round(100*(out$ESPRIT_yr - out$ML_on_component_yr)/out$ML_on_component_yr, 0)
print(out, row.names = FALSE)
write.csv(out, here::here("harmonic_test", "out", "ssa_vs_ml_real_res59.csv"), row.names = FALSE)
