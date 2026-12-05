# Prüfskripte zu forcing_split (Nachprüfung, NICHT vorab festgelegt)

Stand 2026-12-05. Diese Skripte stammen von zwei unabhängigen Prüfern (Claude-Subagenten). Sie wurden gegen den **ersten Lauf** gerechnet, also gegen `out_v1_2026-12-05/10_forcing_split_v1.R` (vor Amendment 2). Ihre Ergebnisse stehen in den `.log`- und `.csv`-Dateien hier.

| Datei | Prüfer | Inhalt |
|---|---|---|
| `review1/check1.R` … `check5.R` | Prüfer 1 (Haiku 5.5) | Nachrechnung der Ausgaben, Parameterzählung im AIC, Q4-Regel, Q3a-Bootstrap |
| `setup.R` | Prüfer 3 (Opus 5.5) | lädt die Funktionen aus den Zeilen 3–24 des Hauptskripts |
| `c1_data_noise_tau.R`, `c1.log`, `c1_tau_profile_y1F2.csv` | Prüfer 3 | Datenprüfung, Rauschmodelle der Reste, Profil der Gedächtniszeit tau (Mittelmeer, F2) |
| `c2_noise_null.R`, `c2.log`, `c2_noise_null_y1F2.csv` | Prüfer 3 | Q1-Test mit trägerem Rauschen: ARMA(1,1), AR(2), langes Gedächtnis (ARFIMA) |
| `c3_window_F1.R`, `c3.log`, `c3_window_F1_pvalues.csv` | Prüfer 3 | p-Werte für das Fenster 1880–2019 (AR(1) und ARMA(1,1)) |
| `c4_q3_q4.R`, `c4.log` | Prüfer 3 | Q3a-Empfindlichkeit gegenüber tau, Entartung der Richards-Anpassungen (M3) in Q4 |

**Zum erneuten Ausführen** aus dem Ordner `forcing_split/` starten (`Rscript checks/c1_data_noise_tau.R`, danach `c2`, `c3`, `c4`). In dieser Kopie sind die Pfade relativ gemacht (`setwd(".")`, `source("checks/setup.R")`, `OUT <- "checks"`). `c1` schreibt `checks/c1_fits.rds`, die `c2` braucht (die `.rds` ist hier nicht enthalten).
- `setup.R` liest `10_forcing_split.R` Zeilen 3–24. Seit Amendment 2 hat sich das Hauptskript geändert (eine Zeile mehr, Strafterm für die Periode). Für identische Zahlen wie in den Logs stattdessen `out_v1_2026-12-05/10_forcing_split_v1.R` lesen.

Die Statistik in `c2` und `c3` verwendet die Zählweise des ersten Laufs. Dort ist dAIC um 2 kleiner als nach Amendment 2. Die p-Werte sind davon nicht berührt, weil beobachteter Wert und Zufallsreihen gleich verschoben werden.
