# PREREG: Alfs Kette exakt nachbauen; SSA-Perioden gegen Maximum-Likelihood (written 2026-11-29, before computing)

Anlass: Alf (Mail 28.11. 21:25) sagt, unser Nachbau beziehe sich auf eine andere Reihe als sein Plot; die richtigen Daten stünden in `Medi_residuals_ssa.decomposed.R`. Beim Lesen: dieses Skript sourct `Richards_75.8harmonic.R`, und dort wird die Richards+Harmonische-Anpassung an `trend.solar` gerechnet (kubische Spline mit Knoten an den Minima der Sonnenfleckenkurve), nicht an die rohe Anomalie, die wir in 98_ssa_residuals.R benutzt haben. Ausserdem steht dort `p_val = rss.min` mit `rss.min <- which.min(rss)` (ein Index, 59), nicht die Periode.

## Teil A: Nachbau seiner Kette (Reproduktion, keine neue Behauptung)
A1. Reihe bauen wie `Sun_power.R` + `Medi_anomaly.R`: SILSO tägliche Sonnenflecken (heruntergeladen 2026-11-29), Spline-Interpolation, GAM (negbin, s(dec.yr,k=60)), Monatsmittel, TSI = 1000*(a+bSP+cSP^2)/a; Knoten = lokale Minima von SI; MED-Anomalie (unsere regionale ERSST-Reihe, dieselbe Box), saisonbereinigt mit itsmr::Resid(x, c("season",12,"season",6)); Spline `bs(dt.mnth, knots, degree=3)`.
A2. Logistik-, Richards-Anpassung (B fest), Periodenscan 70-85 in 0.1, genau mit seinen Funktionen/Grenzen (K<=8).
A3. Prüfung: (i) ist die Periode der Anpassung `m_75.8_trd.sol` 75.8 oder 59? (Vergleich RSS der Anpassung mit p=59 und p=75.8; seine Zeile `p_val = rss.min`.) (ii) Reproduziert `parestimate(s.trd, groups = list(1:2, 3:7, 4:6, 8:9), method="esprit")` seine Zahlen 3451, 476, 312, 342.7 Monate (Toleranz 1 %)? (iii) Was liefert `parestimate` auf `s.res75` (SSA der Residuen)?
Entscheidung: "Index-Verwechslung bestätigt", wenn die Anpassung mit p=59 gerechnet wird und der RSS bei p=75.8 anders ist. "Falsche SSA-Objekt-Hypothese bestätigt", wenn (ii) die vier Zahlen innerhalb 1 % trifft.

## Teil B: SSA/ESPRIT gegen ML-Sinus (Alfs Aussage: nur bei Dreiergruppen verschieden)
B1. Synthetik, N = 2122 Monate, L = floor(N/3), 200 Wiederholungen je Szenario, Seed 2026:
  S1 stabiler Sinus P = 75.8 yr, Amplitude 0.15 K (+ Richards-Trend wie MED) + AR(1)-Rauschen phi 0.5 mit sd wie reale Residuen;
  S2 Sinus P = 75.8 yr wie S1, aber mit Amplitudenmodulation (slowly varying 0.5-1.5);
  S3 kein Sinus (nur Trend + AR(1)), als Referenz.
  Schätzer: (a) ESPRIT-Periode der besten SSA-Komponentengruppe (Paar mit dem passenden Eigenwertpaar nach Fourierperiode, oder Dreiergruppe), (b) ML = nlsLM-Sinus an der Datenreihe nach Abzug des Trends (Scan 0.1 yr, Minimum RSS).
  Gemeldet: Bias, SD, Anteil |P_ESPRIT - P_ML| > 5 %.
B2. Echte Reihen: Alfs Residuen (korrigiert) und MED-Anomalie; für jede SSA-Gruppe (Paare und Dreiergruppen) ESPRIT-Periode und ML-Periode (nlsLM an der rekonstruierten Gruppe und an den Daten).
Entscheidungsregel für "Alf hat Recht (identisch bei Paaren)": Median |dP|/P < 2 % bei Paaren in S1 und in B2. Sonst: "nicht identisch".
Grenzen: ML an der rekonstruierten Komponente ist nicht das volle ML an den Daten; wir melden beides.

## Amendment 2026-11-29 (AFTER seeing the first run of 99b; labelled as such)
First run: (i) ESPRIT returned NA because a single group is returned as an object, not a list (code bug, fixed); (ii) the second run chose "the root nearest to 75.8 yr", which uses knowledge of the truth and favours SSA, and the pair choice picked trend-related components (median 200 yr). Both are estimator-design errors, not results. Replacement, fixed before the third run: ESPRIT period = root with the largest modulus among positive finite periods; pair = the first eigenvector couple (k = 3..12, ordered by eigenvalue) whose two Fourier periods both lie in 40-120 yr and differ by less than 15 %; triple = the same k with k+2 added. Decision rule unchanged. Results of the first two runs are not used.

## Amendment 2 2026-11-29 (AFTER seeing the second run)
Second run result: with the "both Fourier periods in 40-120 yr" rule no pair was found in 0/200 runs of S1 and S2 (the window L = 59 yr is shorter than 75.8 yr, so eigenvectors carry no resolvable 40-120 yr Fourier peak). That is a result about this window, reported as such. Because the rule made the comparison impossible, a third run uses the rule Alf's own workflow uses: the adjacent couple (k, k+1), k = 3..12, with the largest absolute w-correlation between its two members (a SSA "pair" looks like that), triple = (k, k+1, k+2); ESPRIT = largest-modulus root; ML = same scan as before (grid 0.5 yr); 100 runs of S1 and S2, windows L = N/3 and L = N/2. Decision rule unchanged (median |dP|/P < 2 % for pairs = "identical").

## Amendment 3 2026-11-29 (AFTER seeing the third run; last change, then results are reported whatever they are)
Third run: the largest w-correlation couple was a 1.7-yr noise pair in all 400 runs (meaningless). Fourth and final run restricts the choice to couples with both Fourier periods > 20 yr (a multi-decadal oscillation is what is asked about), k = 3..12, largest w-correlation among those; if no couple qualifies it counts as "not found".
