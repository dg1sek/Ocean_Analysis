# PREREG: Fensterlänge der SSA und das "farbige Restrauschen" (geschrieben 2026-11-30 vor der Rechnung)

Frage (Alfs Mail vom 30.11.): Das Residuum nach Richards + 75,8-Jahre-Harmonischer ist kein weißes Rauschen (Elemente neben der Diagonalen der Korrelationsmatrix). Ist das physikalisch oder durch die Methode (Fensterlänge L der SSA) verursacht?

Daten: `residuum_modell` aus `out/02_richards_harmonisch.rds` (N = 2122 Monate, Mittelmeer-Kette wie im Original).

Fensterlängen L = 300, 400, 500, 600, 707 (= floor(N/3), Original), 800 (alle <= N/2).

Je L (SSA mit den 20 führenden Komponenten, gewichtete Korrelation wcor):
- **A1** Mittel der Beträge der Nebendiagonalen-Elemente der wcor-Matrix der Komponenten 1:20 (`offdiag`).
- **A2** Vergleichswert aus 200 Surrogaten desselben N und gleicher Streuung, bei demselben L: (i) weißes Rauschen, (ii) AR(1) mit dem AR(1)-Koeffizienten des Residuums. Überschuss = `offdiag` des Residuums minus Median der Surrogate; Perzentil des Residuums in der Surrogatverteilung.
- **A3** Varianzanteil der Komponenten 1:4 und 1:10 (Anteil der Eigenwerte).
- **A4** ESPRIT-Periode (Jahre) der Paare 1:2, 3:4, 5:6, 7:8, 9:10 (nur endliche, positive Perioden, die mit dem größten Modul).
- **A5** Ljung-Box-Test (Lag 24) der Reste nach Abzug der Komponenten 1:4, und Lag-1-Autokorrelation dieser Reste.

Entscheidungsregeln (vorab):
- **R1 "farbig, nicht Methode":** Das Residuum liegt bei **allen** sechs L über dem 95. Perzentil der weißen Surrogate **und** bei mindestens fünf von sechs über dem 95. Perzentil der AR(1)-Surrogate. Dann ist das Nebendiagonalen-Muster nicht durch die Fensterlänge erklärbar (aber weiterhin ohne Aussage zur Ursache).
- **R2 "Methode / Fenster":** Bei mindestens zwei L liegt das Residuum innerhalb der AR(1)-Surrogate (<= 95. Perzentil). Dann hängt der Befund vom Fenster ab.
- Dazwischen: "gemischt", wird so berichtet.
- **R3 Stabilität der Hauptperiode:** Die Periode des ersten Paares 1:2 ist stabil, wenn (max - min) < 15 % des Medians über alle sechs L.
- **R4 Verteilung auf Paare:** Für jedes L zähle ich die Paare aus A4 mit Perioden innerhalb von +-10 % der Periode des ersten Paares. Mehr als ein solches Paar = Schwingung auf mehrere Paare verteilt (Alfs "Dreier-Kombination"); berichtet je L.
- Keine Mehrfach-Test-Korrektur nötig für R1-R3 (Regeln über alle L gemeinsam); A5 und A3 sind beschreibend.

Grenzen (vorab): Eine SSA-Zerlegung der kurzen Reihe mit L ~ N/3 hat selbst Nebendiagonalen-Anteile durch das Fenster (Leck); genau das messen die Surrogate. Surrogate AR(1) enthalten keine Schwingung; ein Residuum mit echter Quasi-Schwingung liegt deshalb über ihnen, ohne dass das etwas über die Ursache sagt. Die Reihe ist ein Spline-Trend-Residuum (glatt), kein Messrauschen.
