# 71_ssa_windows.R -- SSA window length diagnostic (PREREG_oos_ssa.md, part B). Run: Rscript 71_ssa_windows.R
# ---- Reihenfolge und Dateien (Stand 2026-12-02) ----------------------------------------
# Start: Rscript harmonic_test/71_ssa_windows.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt), oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here (oder .Rproj); Paket "here" nötig.
# Liest:   data/global_series.csv; data/regional_monthly_ersst.csv
# Erzeugt: out/ssa_windows.csv
# Vorher auszuführen: nichts (läuft allein)
# ------------------------------------------------------------------------------------
# Rssa: Paket für die Singulärspektrum-Analyse (SSA).
suppressMessages(library(Rssa))
rg <- read.csv(here::here("harmonic_test", "data", "regional_monthly_ersst.csv"))
gl <- read.csv(here::here("harmonic_test", "data", "global_series.csv"))
# Jahresmittel, nur bis 2025.
ann <- function(df, col) {
  d <- df[df$year <= 2025, ]
  tapply(d[[col]], d$year, mean)
}   # complete years only (2026 has 10 months)
S <- list(GLOBAL = ann(gl, "ersst"), MED = ann(rg, "MED"))
# Länge der Jahresreihe (1850-2025). Ls = getestete Fensterlängen der SSA: N/2, N/3, N/4, 40, 60,
# 80.
N <- 176
Ls <- c(N/2, floor(N/3), N/4, 40, 60, 80)
# Periode des stärksten Gipfels einer Reihe (FFT), um jeder SSA-Komponente eine Periode zuzuordnen.
per_of <- function(v) {
  f <- Mod(fft(v - mean(v)))[2:(length(v) %/% 2)]
  k <- which.max(f)
  length(v) / k
}
out <- list()
# Für jede Reihe und jede Fensterlänge: SSA rechnen, die 8 größten Komponenten, deren Anteile und
# Perioden.
for (nm in names(S)) for (L in Ls) {
  y <- as.numeric(S[[nm]])
  s <- ssa(y, L = L)
  ne <- 8
  # w-Korrelation: Wie stark überlappen sich zwei Komponenten? Hohe Werte zwischen den ersten dreien
  # heißen, SSA trennt Trend und Schwingung nicht sauber.
  W <- wcor(s, groups = as.list(1:ne))
  sh <- round(100 * s$sigma[1:ne]^2 / sum(s$sigma^2), 1)
  U <- s$U[, 1:ne, drop = FALSE]
  pe <- round(apply(U, 2, per_of), 1)
  W13 <- W[1:3, 1:3]
  m13 <- max(abs(W13[upper.tri(W13)]))
  wmax <- apply(abs(W[1:ne, 1:ne] - diag(ne)), 1, max)
  # Gibt es eine Komponente mit einer Periode zwischen 60 und 100 Jahren (außer der ersten)? Zeigt,
  # ob SSA bei dieser Fensterlänge die ~80-Jahre-Linie überhaupt auflösen kann.
  has <- any(pe >= 60 & pe <= 100 & seq_len(ne) > 1)
  out[[length(out)+1]] <- data.frame(series = nm, L = L, max_wcor_1to3 = round(m13, 2),
      pair_60_100 = has, share_1to3 = paste(sh[1:3], collapse = "/"),
      periods_1to8 = paste(pe, collapse = ","))
  print(out[[length(out)]], row.names = FALSE)
}
# Tabelle speichern.
write.csv(do.call(rbind, out), here::here("harmonic_test", "out", "ssa_windows.csv"), row.names = FALSE)
