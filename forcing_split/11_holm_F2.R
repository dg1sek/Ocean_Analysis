# 11_holm_F2.R -- Holm-Korrektur fuer Q1 (F2, Fenster 1850-2019) ueber y1 (Mittelmeer) und y2 (global), wie in PREREG_forcing_split.md festgelegt.
# Liest out/Q1_Q2_sinus.csv. p = 0 bedeutet: kein der 1000 Surrogate erreichte den Beobachtungswert; als obere Schranke 1/(1000+1) verwendet.
d <- read.csv("out/Q1_Q2_sinus.csv")
s <- d[d$forcing == "F2" & d$from == 1850, c("series", "best_P", "dAIC", "p")]
s$p_used  <- pmax(s$p, 1/1001)
s$p_holm  <- p.adjust(s$p_used, method = "holm")
print(s, row.names = FALSE)
write.csv(s, "out/Q1_Holm_F2.csv", row.names = FALSE)
