# PREREG: Alf's 5.4-yr component in the solar-power proxy (written 2026-12-01 ~15:15, before any SSA of the proxy is run by us)

Trigger: Alf's mail of 2026-12-01 14:34 (from_alf/2026-12-01_1434_*): SSA of `S_power_variation$SI` (N = 2507 months, L = 835) gives "eine sehr klare Periode mit 5.4 Jahren ... 65 Monate" (group 11:12); he reads 5.7 about half of 11.3 yr as a hint of a multiplication of direct and indirect solar effects. Question: is the component an independent oscillation, or does it follow from the shape of the 11-yr cycle and from his proxy construction?

Series: rebuilt exactly as `99a_alf_chain.R` (SILSO daily V2.0 -> spline -> GAM negbin -> monthly mean `fit`; SI = 1000 (a + b fit + c2 fit^2)/a minus mean, a = 1365.66, b = 0.0136, c2 = -7.6e-6). SSA with Rssa, L = floor(N/3), N expected 2507 (if our N differs, the difference is reported).

## Tests
- **S1 Reproduction:** wcor of components 1:20; ESPRIT periods for his groups 1:2, 1:4, 5:6, 7:8, 7:10, 11:12 (months). Rule: his claim "65 months in 11:12" is reproduced if our estimate is within 65 +- 7 months.
- **S2 Linear control:** the same SSA on `fit` (monthly sunspot number, no quadratic term): is there a component within 10 % of the same period, and what share of the variance does it carry compared with S1? Also report the ratio of the quadratic term to the linear term in SI (c2 fit / b) at the maxima.
- **S3 Harmonics:** periodogram of `fit` (zero-padded, Hann window): peaks near P1, P1/2, P1/3 where P1 is the main peak; report the ratio P1/peak2.
- **S4 Synthetic waveform:** a strictly periodic series built from the average Schwabe-cycle shape (mean of the cycles between the solar minima in `fit`, resampled to 10.8-yr = the S1 period of group 1:2), repeated over the same N, no noise, no other frequency; the same SSA (L = floor(N/3)) and ESPRIT: is there a pair near P/2?
- **S5 Code check:** evaluate in R `mean(128, 147)` and `mean(100, 127)` and compare with `mean(c(128, 147))`.

## Decision rule (stated before)
"The 5.4-yr component is a harmonic (waveform) effect of the Schwabe cycle and not an independent oscillation" if S1 reproduces 65 +- 7 months AND the ratio of its period to the group 1:2 period is within 0.5 +- 0.05 AND (S2 shows a component within 10 % of the same period OR S4 produces a pair within 10 % of P/2). "Independent oscillation, not explained by waveform" if neither S2 nor S4 reproduces it. Otherwise "undecided". Whatever the result, no claim on a physical mechanism (direct x indirect effects) and no claim on climate links; this is only about the proxy itself.
Limits: SSA components of a quasi-periodic, amplitude-modulated series split across several pairs (as in earlier tests); a harmonic of the waveform and a physical "multiplication" are mathematically the same thing at the level of the sunspot series (a product of two same-frequency terms contains twice the frequency); the test cannot say which physical process stands behind it.
