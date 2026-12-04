# 02_richards_harmonisch.R -- Eingang: out/01_*. Ausgang: out/02_richards_harmonisch.rds
# Aufgabe: Richards-Kurve (b aus logistischer Anpassung) + Harmonische an den SOLAR-TREND anpassen (nicht an die Anomalie selbst,
# so wie in Alfs Skript: y_vec = trd.sol), Periode 70-85 Jahre in 0.1er-Schritten scannen, beste Periode nehmen, Residuum bilden.
source(here::here("ocean_basins_clean", "scripts", "00_einstellungen.R"))
# Schutzzeile: Skript 01 muss vorher gelaufen sein.
if (!file.exists(here::here("ocean_basins_clean", "out", "01_anomalie_solartrend.rds"))) stop("Datei fehlt: out/01_anomalie_solartrend.rds -- zuerst scripts/01_anomalie_solartrend.R ausführen")
# Ergebnis von Skript 01 laden. Angepasst wird, wie in Alfs Skript, der solare Trend (nicht die
# Anomalie selbst).
e01   <- readRDS(here::here("ocean_basins_clean", "out", "01_anomalie_solartrend.rds"))
reihe <- e01$reihe
zeit  <- reihe$zeit_jahr
wert <- reihe$solartrend
# Schritt 1: logistische S-Kurve anpassen. Daraus kommt die Steilheit b (b_fest).
fit_log   <- fit_logistisch(zeit, wert)
start_log <- coef(fit_log)
b_fest <- start_log[["B"]]
# Schritt 2: Richards-Kurve (verallgemeinerte S-Kurve mit Formparameter nu) mit festem b.
fit_rich  <- fit_richards_b_fest(zeit, wert, b_fest, start_log)
start_rich <- coef(fit_rich)
# Schritt 3: Richards-Kurve plus Sinus; Periode 70-85 Jahre in 0,1-Schritten abtasten, je Periode
# eine Anpassung.
scan      <- scan_perioden(zeit, wert, b_fest, start_rich, einstellung$perioden_scan)
# Die beste Periode ist die mit der kleinsten Restquadratsumme (rss). Wichtig: der WERT der Periode
# (z.B. 75,8), nicht der Zeilenindex. In Alfs Original wird der Index verwendet (siehe
# harmonic_test/99a).
beste_periode <- scan$periode_jahre[which.min(scan$rss)]    # der WERT der Periode, nicht der Zeilenindex
fit_beste <- fit_richards_harmonisch(zeit, wert, b_fest, start_rich, beste_periode)
# Modellkurve und Reste (Residuum = Trend minus Modell) für die SSA in Skript 03.
reihe$modell     <- as.numeric(predict(fit_beste))
reihe$residuum_modell <- as.numeric(resid(fit_beste))
cat(sprintf("logistisch: %s\nRichards (b fest): %s\nbeste Periode %.1f Jahre, RSS %.4f\n",
    paste(round(coef(fit_log), 3), collapse = " "), paste(round(start_rich, 3), collapse = " "),
    beste_periode, min(scan$rss, na.rm = TRUE)))
# Ergebnisse speichern, Scan als Tabelle, Abbildung von Trend und Modell.
saveRDS(list(reihe = reihe, scan = scan, beste_periode = beste_periode,
    koeffizienten = coef(fit_beste), b_fest = b_fest),
    here::here("ocean_basins_clean", "out", "02_richards_harmonisch.rds"))
write.csv(scan, here::here("ocean_basins_clean", "out", "02_scan_perioden.csv"), row.names = FALSE)
ggplot(pivot_longer(reihe[, c("zeit_jahr", "solartrend", "modell")], -zeit_jahr),
    aes(zeit_jahr, value, col = name)) + geom_line() +
  labs(x = NULL, y = "Anomalie", col = NULL,
      title = "Solar-gekoppelter Trend und Richards + Harmonische",
      subtitle = sprintf("Periode %.1f Jahre", beste_periode))
ggsave(here::here("ocean_basins_clean", "abb", "02_trend_und_modell.png"), width = 8, height = 4)
