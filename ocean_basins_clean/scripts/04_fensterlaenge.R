# 04_fensterlaenge.R -- PREREG_fenster.md. Eingang: out/02_*. Ausgang: out/04_fenster_*.csv. Rscript scripts/04_fensterlaenge.R
source(here::here("ocean_basins_clean", "scripts", "00_einstellungen.R"))
# Schutzzeile: Skript 02 muss vorher gelaufen sein.
if (!file.exists(here::here("ocean_basins_clean", "out", "02_richards_harmonisch.rds"))) stop("Datei fehlt: out/02_richards_harmonisch.rds -- zuerst scripts/02_richards_harmonisch.R ausführen")
# parallel: mehrere Kerne (6). Fester Zufallsstart mit unabhängigen Strömen.
suppressMessages(library(parallel))
set.seed(2026, kind = "L'Ecuyer-CMRG")
# Reste des Richards-plus-Sinus-Modells aus Skript 02.
res <- readRDS(here::here("ocean_basins_clean", "out", "02_richards_harmonisch.rds"))$reihe$residuum_modell
N <- length(res)
# Getestete Fensterlängen der SSA (Monate) und Zahl der Zufallsreihen (200).
L_liste <- c(300, 400, 500, 600, 707, 800)
n_sur <- 200
# Trägheit (AR(1)) und Streuung der Reste, für die Zufallsreihen.
phi <- {
  r <- res - mean(res)
  sum(r[-1]*r[-N])/sum(r^2)
}
sd_res <- sd(res)
# Kennzahl: mittlerer Betrag der w-Korrelationen zwischen verschiedenen Komponenten. Hoch =
# Komponenten überlappen stark.
offdiag <- function(x, L) {
  s <- ssa(x, L = L, neig = 20)
  W <- abs(as.matrix(wcor(s, groups = 1:20)))
  mean(W[row(W) != col(W)])
}
# ESPRIT-Periode eines Komponentenpaares in Jahren (Wurzel mit größtem Betrag).
periode_paar <- function(s, g) {
  pe <- parestimate(s, groups = list(g), method = "esprit")
  p <- pe$periods
  m <- pe$moduli
  ok <- is.finite(p) & p > 0 & p < 1e5
  if (!any(ok)) NA_real_ else p[ok][which.max(m[ok])]/12
}
# Für jede Fensterlänge: Kennzahl der echten Reste, verglichen mit je 200 Zufallsreihen aus weißem
# Rauschen und aus AR(1)-Rauschen. Dazu Anteile der Komponenten, Perioden der Paare und ein Test
# (Ljung-Box) auf Struktur im Rest.
ergebnis <- lapply(L_liste, function(L) {
  s <- ssa(res, L = L, neig = 20)
  W <- abs(as.matrix(wcor(s, groups = 1:20)))
  od <- mean(W[row(W) != col(W)])
  sw <- unlist(mclapply(1:n_sur, function(i) offdiag(rnorm(N, 0, sd_res), L), mc.cores = 6))
  sa <- unlist(mclapply(1:n_sur,
      function(i) offdiag(as.numeric(stats::filter(rnorm(N + 200, 0, sd_res*sqrt(1 - phi^2)), phi,
          method = "recursive"))[-(1:200)], L),
      mc.cores = 6))
  ev <- s$sigma^2
  tot <- sum(embed(res, L)^2)
  share4 <- 100*sum(ev[1:4])/tot
  share10 <- 100*sum(ev[1:10])/tot   # Anteil an der Gesamtsumme der Quadrate der Trajektorienmatrix
  paare <- list(`1:2` = 1:2, `3:4` = 3:4, `5:6` = 5:6, `7:8` = 7:8, `9:10` = 9:10)
  pp <- sapply(paare, function(g) periode_paar(s, g))
  rest <- res - as.numeric(reconstruct(s, groups = list(a = 1:4))$a)
  lb <- Box.test(rest, lag = 24, type = "Ljung-Box")
  data.frame(L = L, offdiag = od, med_weiss = median(sw), p95_weiss = quantile(sw, .95),
      perz_weiss = 100*mean(sw < od), med_ar1 = median(sa), p95_ar1 = quantile(sa, .95),
      perz_ar1 = 100*mean(sa < od),
      anteil_1_4 = share4, anteil_1_10 = share10, per_12 = pp[1], per_34 = pp[2],
      per_56 = pp[3], per_78 = pp[4], per_910 = pp[5],
      n_paare_gleiche_periode = sum(abs(pp - pp[1])/pp[1] <= .10, na.rm = TRUE),
      LB_p_rest14 = lb$p.value, lag1_rest14 = {
        r <- rest - mean(rest)
        sum(r[-1]*r[-length(r)])/sum(r^2)
      })
})
# Tabelle speichern.
tab <- do.call(rbind, ergebnis)
rownames(tab) <- NULL
print(round(tab, 4), row.names = FALSE)
write.csv(tab, here::here("ocean_basins_clean", "out", "04_fenster_ergebnis.csv"), row.names = FALSE)
# Entscheidungen nach der Vorabregel: R1 = die Struktur ist "farbig" (nicht nur Methodeneffekt), R2
# = hängt vom Fenster ab, R3 = Hauptperiode stabil über die Fenster (Spannweite unter 15 % des
# Medians), R4 = Zahl der Paare mit gleicher Periode.
R1 <- all(tab$offdiag > tab$p95_weiss) && sum(tab$offdiag > tab$p95_ar1) >= 5
R2 <- sum(tab$offdiag <= tab$p95_ar1) >= 2
rel <- (max(tab$per_12) - min(tab$per_12))/median(tab$per_12)
cat(sprintf("\nR1 (farbig, nicht Methode): %s | R2 (Methode/Fenster): %s | R3 Hauptperiode stabil: %s (Spannweite %.1f %% des Medians; Perioden %s)\n",
    R1, R2, rel < .15, 100*rel, paste(round(tab$per_12, 1), collapse = "/")))
cat("R4 Paare mit gleicher Periode je L:",
    paste(tab$L, tab$n_paare_gleiche_periode, sep = ":", collapse = "  "), "\n")
