# 03_ssa_residuum.R -- Eingang: out/02_*. Ausgang: out/03_ssa_residuum.rds
# Aufgabe: SSA des Modellresiduums mit zwei Fensterlaengen (floor(N/3) wie im Original, und 600 Monate), Korrelationsmatrizen,
# Rekonstruktion der Komponentenpaare, Perioden (ESPRIT). Jede Rekonstruktion benutzt das SSA-Objekt SEINER Fensterlaenge.
source(here::here("ocean_basins_clean", "scripts", "00_einstellungen.R"))
if (!file.exists(here::here("ocean_basins_clean", "out", "02_richards_harmonisch.rds"))) stop("Datei fehlt: out/02_richards_harmonisch.rds -- zuerst scripts/02_richards_harmonisch.R ausführen")
e02 <- readRDS(here::here("ocean_basins_clean", "out", "02_richards_harmonisch.rds"))
reihe <- e02$reihe
res <- reihe$residuum_modell
N <- length(res)
fenster_a <- if (is.null(einstellung$ssa_fenster_a)) floor(N / 3) else einstellung$ssa_fenster_a
fenster_b <- einstellung$ssa_fenster_b
ssa_a <- ssa(res, L = fenster_a)
ssa_b <- ssa(res, L = fenster_b)
gruppen_a <- list(haupt = 1:2, zweit = 3:4, dritt = 14:15,
    viert = 19:20)          # Paare wie in Alfs Skript (Fenster floor(N/3))
gruppen_b <- list(haupt = 1:2, zweit = 3:4, dritt = 10:11, viert = 14:15,
    fuenft = 16:17)   # Paare wie in Alfs Skript (Fenster 600)
ergebnis <- list(
    fenster = c(a = fenster_a, b = fenster_b),
    wcor_a = wcor_tabelle(ssa_a), wcor_b = wcor_tabelle(ssa_b),
    paare_a = rekonstruktion_tabelle(ssa_a, gruppen_a, reihe$zeit_jahr),
    perioden_a = perioden_esprit(ssa_a, gruppen_a),
    paare_b = rekonstruktion_tabelle(ssa_b, gruppen_b, reihe$zeit_jahr),
    perioden_b = perioden_esprit(ssa_b, gruppen_b),
    hauptkomponenten_b = rekonstruktion_tabelle(ssa_b, list(erste4 = 1:4), reihe$zeit_jahr)$erste4,
      # Komponenten 1:4 aus dem 600er-Objekt
    hauptkomponenten_a = rekonstruktion_tabelle(ssa_a, list(erste4 = 1:4),
        reihe$zeit_jahr)$erste4)  # zum Vergleich aus dem floor(N/3)-Objekt
cat("Fenster:", fenster_a, "und", fenster_b, "\nPerioden (Jahre), Fenster a:\n")
print(ergebnis$perioden_a |> mutate(periode_jahre = round(periode_jahre, 1)))
cat("Perioden (Jahre), Fenster b:\n")
print(ergebnis$perioden_b |> mutate(periode_jahre = round(periode_jahre, 1)))
saveRDS(ergebnis, here::here("ocean_basins_clean", "out", "03_ssa_residuum.rds"))
plot_wcor(ergebnis$wcor_a, "Korrelationsmatrix Residuum", sprintf("L = %d", fenster_a))
ggsave(here::here("ocean_basins_clean", "abb", "03_wcor_a.png"), width = 6, height = 6)
plot_wcor(ergebnis$wcor_b, "Korrelationsmatrix Residuum", sprintf("L = %d", fenster_b), "brown")
ggsave(here::here("ocean_basins_clean", "abb", "03_wcor_b.png"), width = 6, height = 6)
