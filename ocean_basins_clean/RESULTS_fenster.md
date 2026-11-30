# Ergebnis: Fensterlänge der SSA und das Restrauschen (Lauf 2026-11-30 abends; Regeln: PREREG_fenster.md; Skript scripts/04_fensterlaenge.R; Zahlen out/04_fenster_ergebnis.csv)

Residuum des Richards+75,8-Jahre-Modells (N = 2122), SSA mit L = 300, 400, 500, 600, 707, 800; 200 Surrogate je L.

| L | Mittel |wcor| Nebendiagonale (Komp. 1:20) | Perzentil unter weißem Rauschen | Perzentil unter AR(1) | Anteil Komp. 1:4 | Periode Paar 1:2 (Jahre) | Paare mit gleicher Periode |
|---|---|---|---|---|---|---|
| 300 | 0,122 | 69 % | 63 % | 99,0 % | 26,7 | 2 |
| 400 | 0,142 | 94,5 % | 91 % | 97,3 % | 26,3 | 3 |
| 500 | 0,127 | 89 % | 59 % | 95,6 % | 26,4 | 2 |
| 600 | 0,131 | 97,5 % | 63 % | 93,3 % | 26,0 | 2 |
| 707 | 0,126 | 95 % | 47 % | 90,2 % | 25,5 | 2 |
| 800 | 0,111 | 88 % | 11 % | 87,5 % | 24,9 | 1 |

- **R1 (farbig, nicht Methode): nicht erfüllt.** Das Residuum liegt nur bei L = 600 und 707 über dem 95. Perzentil weißer Surrogate und bei keinem L über dem 95. Perzentil der AR(1)-Surrogate.
- **R2 (hängt von Methode/Fenster ab): erfüllt.** Bei allen sechs L liegt die Nebendiagonale innerhalb dessen, was ein AR(1)-Rauschen mit derselben Autokorrelation (phi ca. 0,99, Residuum ist glatt) bei gleichem Fenster erzeugt. Bei L = 800 liegt sie sogar bei nur 11 % der AR(1)-Surrogate.
- **R3 (Hauptperiode stabil): erfüllt.** Das erste Paar liegt zwischen 24,9 und 26,7 Jahren (Spannweite 7 % des Medians); die Periode driftet leicht mit wachsendem L (26,7 → 24,9).
- **R4:** Bei jedem L außer 800 haben mindestens zwei Paare dieselbe Periode (ca. 26–28 Jahre), bei L = 400 sogar drei. Dieselbe Schwingung ist also über mehrere Komponentenpaare verteilt (Alfs Dreier-Kombination), und wie viele Paare es sind, hängt vom Fenster ab.
- Beschreibend: Die Komponenten 1:4 tragen 87 bis 99 % der Varianz (nimmt mit L ab). Ljung-Box der Reste nach Abzug von 1:4: p < 1e-10 bei allen L, Lag-1-Autokorrelation 0,93–0,97. Die Reste sind also stark autokorreliert (glatt), aber das ist das, was ein glatter Residuumsverlauf immer hat.

Lesart: Das Muster neben der Diagonalen ist **nicht von dem zu unterscheiden, was ein stark autokorreliertes Rauschen bei diesem Fensterverfahren von selbst hervorbringt**. Die Zahlen sprechen also weder für eine zusätzliche physikalische Struktur noch dagegen; sie zeigen, dass die Nebendiagonale kein belastbares Maß dafür ist. Ob das Rauschen selbst physikalisch ist, beantwortet diese Analyse nicht. Grenzen: eine Messzahl (Mittel der Beträge), AR(1) als einziges farbiges Vergleichsrauschen, Residuum eines Spline-Trends (nicht Messrauschen), Surrogate ohne Schwingung.
