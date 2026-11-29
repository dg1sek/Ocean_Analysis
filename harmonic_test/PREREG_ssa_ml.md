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

## Part C 2026-11-29 (written before computing; reply of Alf 12:00 asks whether the two-step nonlinear fit can end in a local minimum)
Series: `trend.solar` as rebuilt in 99a (out/alf_chain.rds). Model: his Richards + harmonic with period fixed at 75.8 yr.
C1 Two-step (his): B from the logistic fit, then A,K,nu,t0,alpha,beta (K <= 8). RSS reference 17.351 (99a).
C2 One-step: all of A,K,nu,B,t0,alpha,beta free, multi-start (nu0 in .3,.6,1.5,3,6; K0 in 2,4,8,15; B0 in .03,.06,.1,.15,.25), same bounds (K <= 8; B in (0.001, 2)), and a variant with K <= 50. Report best RSS, parameters, number of starts reaching it.
Rule: "two-step ends in a local minimum" if C2 reaches an RSS lower than 17.351 by more than 1 % (0.17) with a K, nu, B that differ clearly; otherwise "no evidence".
C3 Residual check for his `summary()` p-values: lag-1 and lag-12 autocorrelation of the residuals of the C1 fit and the Durbin-Watson statistic; if the lag-1 autocorrelation exceeds 0.9 the usual p-values (which assume independent errors) are not valid.
C4 Reproducibility test he can run: RSS of `m_75.8_trd.sol` (sum(resid(m_75.8_trd.sol)^2)) is 17.35 if period 75.8 was used, 49.75 if period 59 was used; sd(resid) 0.09 or 0.15.
Amendment (after seeing the first C2 run, 4 of 100 free starts converged, best RSS 20.32 > 17.35 although the two-step solution lies inside the same parameter space, so free multi-start is unreliable here): C2 is replaced by a profile over B: B on a grid 0.01..0.40 (step 0.01), all other parameters free with 12 starts each (nu0 .3,.6,1.5,3; K0 2,4,8), K <= 8 and K <= 50. The B with the lowest RSS is the one-step optimum. Rule unchanged.

## Part D 2026-11-29 (written before computing; Siegfried: "wiederhole die Residuen-Analyse"; Alf fixed `p_val` at 12:31 so the residuals belong to the 75.8-yr fit)
Chain exactly as in 99a (trend.solar spline, logistic -> Richards with B fixed (K <= 8) -> + harmonic with period FIXED at 75.8 yr (the scan minimum), residuals, SSA L = floor(N/3)); the new ingredient is that parestimate is applied to the SSA of the residuals (his object `s.res.tot`).
D1 Real series: eigenvalue shares of components 1-12, Fourier period of each eigenvector (components 3-12), ESPRIT periods for his groups (1:2, 3:7, 4:6, 8:9), w-correlation block structure (which components have |wcor| > 0.8 with each other: pairs/triples).
D2 Knot control (is the 20-30 yr structure from the data or from the knot spacing of ~11 yr?): (a) shift all solar-minimum knots by +3 and +5.5 yr and redo the chain on the real anomaly; report the Fourier period of eigenvector 3..8 and ESPRIT period of group 3:7. (b) 100 surrogates without any oscillation: anomaly = Richards trend (his fit to trend.solar) + AR(1) noise (phi and sd from the real monthly anomaly minus trend.solar), same knots, same chain; report the distribution of the share of variance of components 3-7 and of the dominant eigenvector period among components 3-8.
Rules: "periods are a knot artefact" if (a) the dominant period changes by more than 20 % with the knot shift, or (b) the real share of variance in components 3-7 lies inside the 5-95 % range of the surrogates and the surrogates' dominant period is within 20 % of the real one in at least half of the runs. "From the data" if neither holds.
Limit: the surrogates have AR(1) noise only; real noise has ENSO etc.; the spline smooths the noise by construction, so the surrogate test is a test of the spline filter, not of the full data.
