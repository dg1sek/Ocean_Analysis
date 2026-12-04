# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript harmonic_test/99c_compare_plot.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   out/alf_chain.rds
# Erzeugt: out/alf_chain_resid_groups.png
# Vorher auszuführen: 99a_alf_chain.R
# ------------------------------------------------------------------------------------
# 99c: Abbildung der SSA-Gruppen der beiden Restreihen aus 99a (Periode = Index 59 wie in Alfs
# Skript, und Periode = 75,8 Jahre). Schutzzeile: 99a muss vorher gelaufen sein.
for (f in c("out/alf_chain.rds")) if (!file.exists(here::here("harmonic_test", f))) stop("Datei fehlt: ", f, " -- ", switch(f, "out/alf_chain.rds" = "zuerst 99a_alf_chain.R ausführen"))
suppressMessages(library(Rssa))
ch <- readRDS(here::here("harmonic_test", "out", "alf_chain.rds"))
t <- ch$t
L <- ch$L
png(here::here("harmonic_test", "out", "alf_chain_resid_groups.png"), 2000, 1000, res = 200)
par(mfrow = c(2, 1), mar = c(3, 4, 2, 1))
for (nm in c("res59", "res758")) {
  # SSA der Reste, Rekonstruktion von fünf Gruppen (Basis 1-2, drei Harmonische, alles). Maxima und
  # Minima der Basiskurve werden gedruckt.
  r <- ch[[nm]]
  s <- ssa(r, L = L)
  rc <- reconstruct(s, groups = list(base = 1:2, Har2 = 3:7, Har3 = 4:6, Har4 = 8:9, Full = 1:40))
  b <- as.numeric(rc$base)
  pk <- t[which(diff(sign(diff(b))) == -2) + 1]
  tr <- t[which(diff(sign(diff(b))) == 2) + 1]
  cat(nm, ": base maxima at", round(pk, 0), " minima at", round(tr, 0), " | sd(full) =",
      round(sd(rc$Full), 3), " range(Full) =", round(range(rc$Full), 2), "\n")
  matplot(t, cbind(rc$base, rc$Har2, rc$Har3, rc$Har4, rc$Full), type = "l", lty = 1,
      col = c(2, 3, 4, 6, "olivedrab"), ylab = "resid",
      main = paste("Rebuild with",
          if (nm == "res59") "period = index 59 (as in his script)" else "period = 75.8 yr"))
}
dev.off()
