# Ocean_Basins, aufgeräumter Ablauf (Mittelmeer: Solar-Trend → Richards + Harmonische → SSA des Residuums)

Aufgeräumte Fassung der Kette aus Alf Löfflers Repository `Ocean_Basins` (Skripte `Medi_anomaly.R`, `Richards_75.8harmonic.R`,
`Medi_residuals_ssa.decomposed.R`). **Nur die Struktur ist geändert, nicht die Methode.** Alfs Repositories bleiben unberührt.

## Aufbau
| Ordner/Datei | Inhalt |
|---|---|
| `R/funktionen_daten.R` | Regionalreihe einlesen, Jahresgang entfernen |
| `R/funktionen_solar.R` | Sonnenreihe (TSI), Minima als Knoten, solar-gekoppelter Spline-Trend |
| `R/funktionen_richards.R` | logistische Kurve, Richards (b fest), Richards + Harmonische, Perioden-Scan |
| `R/funktionen_ssa.R` | SSA-Korrelationsmatrix, Rekonstruktion, ESPRIT-Perioden |
| `scripts/00_einstellungen.R` | Pakete, Funktionen laden, alle Einstellungen an einer Stelle |
| `scripts/01_anomalie_solartrend.R` | → `out/01_anomalie_solartrend.rds` |
| `scripts/02_richards_harmonisch.R` | → `out/02_richards_harmonisch.rds`, `out/02_scan_perioden.csv` |
| `scripts/03_ssa_residuum.R` | → `out/03_ssa_residuum.rds` (zwei Fensterlängen) |
| `scripts/04_fensterlaenge.R` | SSA-Fensterlängen 300–800 und das Restrauschen (Regeln: `PREREG_fenster.md`, Ergebnis: `RESULTS_fenster.md`) |
| `tests/` | Vergleich mit Alfs Originalskripten (`vergleich_original.R`, `vergleich_tabelle.R`) |
| `AUFFAELLIGKEITEN.md` | was beim Aufräumen aufgefallen ist (nichts wurde stillschweigend geändert) |

Jeder Schritt liest nur die `.rds`-Datei des vorigen Schritts (kein `source()` von Analyse-Skripten). Funktionen enthalten keine Ausführung.

## Ausführen
Arbeitsordner = dieser Ordner. Daten (nicht im Repository, siehe unten) in `data/` oder per `OCEAN_DATEN=/pfad` angeben:
```
Rscript scripts/01_anomalie_solartrend.R   # ca. 3 Minuten (GAM der Sonnenflecken)
Rscript scripts/02_richards_harmonisch.R
Rscript scripts/03_ssa_residuum.R
```
Pakete: tidyverse, Rssa, minpack.lm, itsmr, mgcv, zoo, splines, purrr.

## Daten
`data/regional_monthly_ersst.csv` (Regionalmittel aus NOAA ERSSTv6, Spalte `MED`; im Ordner `harmonic_test/data` dieses Forks) und
`data/solar/SN_d_tot_V2.0.csv` (SILSO, tägliche Sonnenflecken, siehe sidc.be/SILSO; Nutzungsbedingungen dort, deshalb hier nicht kopiert).
Alfs Version rechnet das Regionalmittel aus dem Raster-Stapel `Ocean_data_update.rds`; hier wird das fertige Regionalmittel verwendet (nur dort ist ein Unterschied zu erwarten).

## Prüfung gegen das Original
`tests/vergleich_original.R` führt Alfs unveränderte Skripte aus (nur das Einlesen der Daten ist ersetzt) und vergleicht Zahl für Zahl (`out/04_vergleich.csv`):
Anomalie, Solartrend, beste Periode (75,8 Jahre), RSS (17,351), Residuum und ESPRIT-Perioden stimmen auf mindestens 1e-12 überein.
Eine Abweichung ist gewollt und im Detail in `AUFFAELLIGKEITEN.md` (Punkt 2) beschrieben.

## Reihenfolge und Arbeitsweise (Stand 2026-12-02)
**Reihenfolge:** `01` → `02` → `03` und `02` → `04`. Jeder Schritt liest nur die `.rds`-Datei des vorigen Schritts aus `out/`; ein Schritt hängt **nicht** vom R-Environment ab. Fehlt die Datei des vorigen Schritts, bricht das Skript mit einem Hinweis ab (zum Beispiel "zuerst scripts/02_richards_harmonisch.R ausführen").

| Skript | Liest | Erzeugt | Vorher |
|---|---|---|---|
| `01_anomalie_solartrend.R` | `data/regional_monthly_ersst.csv`, `data/solar/SN_d_tot_V2.0.csv` (SILSO) | `out/01_anomalie_solartrend.rds` (ca. 3 Minuten, GAM der Sonnenflecken) | nichts |
| `02_richards_harmonisch.R` | `out/01_anomalie_solartrend.rds` | `out/02_richards_harmonisch.rds`, `out/02_scan_perioden.csv`, `abb/02_*.png` | 01 |
| `03_ssa_residuum.R` | `out/02_richards_harmonisch.rds` | `out/03_ssa_residuum.rds`, `abb/03_*.png` | 02 |
| `04_fensterlaenge.R` | `out/02_richards_harmonisch.rds` | `out/04_fenster_ergebnis.csv` | 02 |

**In RStudio:** Projekt öffnen (Projektwurzel = Ordner mit der Datei `.here`), das Skript öffnen, *Session → Restart R*, *Source*. Du brauchst weder `setwd()` noch ein leeres Environment: alle Pfade laufen über `here::here()`, jedes Skript legt seine Objekte selbst an. `source(here::here("ocean_basins_clean", "scripts", "00_einstellungen.R"))` am Anfang jedes Skripts lädt Pakete und Funktionen. Die Ordnerstruktur (`ocean_basins_clean/` mit `R/`, `scripts/`, `out/`, `data/`) muss erhalten bleiben. Die Dateien in `tests/` sind Vergleichswerkzeuge für Alfs Originalskripte und werden aus dem Ordner `ocean_basins_clean/` gestartet (`Rscript tests/vergleich_original.R <Pfad>`).

**Lesbarkeit:** Alle Skripte wurden am 2026-12-02 neu formatiert: eine Anweisung pro Zeile (keine Strichpunkte mehr), eingerückte Blöcke, lange Aufrufe umbrochen. Die Formatierung wurde maschinell geprüft: Der Syntaxbaum jedes Skripts ist **identisch** mit dem vorherigen (kein Zeichen der Rechnung hat sich geändert), und die Ergebnisse eines frischen Laufs stimmen mit den bisherigen Dateien überein.
