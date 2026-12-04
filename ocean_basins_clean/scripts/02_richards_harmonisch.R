# 02_richards_harmonisch.R -- Eingang: out/01_*. Ausgang: out/02_richards_harmonisch.rds
# Aufgabe: Richards-Kurve (b aus logistischer Anpassung) + Harmonische an den SOLAR-TREND anpassen (nicht an die Anomalie selbst,
# so wie in Alfs Skript: y_vec = trd.sol), Periode 70-85 Jahre in 0.1er-Schritten scannen, beste Periode nehmen, Residuum bilden.
source(here::here("ocean_basins_clean", "scripts", "00_einstellungen.R"))
if (!file.exists(here::here("ocean_basins_clean", "out", "01_anomalie_solartrend.rds"))) stop("Datei fehlt: out/01_anomalie_solartrend.rds -- zuerst scripts/01_anomalie_solartrend.R ausführen")
e01   <- readRDS(here::here("ocean_basins_clean", "out", "01_anomalie_solartrend.rds"))
reihe <- e01$reihe
zeit  <- reihe$zeit_jahr
wert <- reihe$solartrend
fit_log   <- fit_logistisch(zeit, wert)
start_log <- coef(fit_log)
b_fest <- start_log[["B"]]
fit_rich  <- fit_richards_b_fest(zeit, wert, b_fest, start_log)
start_rich <- coef(fit_rich)
scan      <- scan_perioden(zeit, wert, b_fest, start_rich, einstellung$perioden_scan)
beste_periode <- scan$periode_jahre[which.min(scan$rss)]    # der WERT der Periode, nicht der Zeilenindex
fit_beste <- fit_richards_harmonisch(zeit, wert, b_fest, start_rich, beste_periode)
reihe$modell     <- as.numeric(predict(fit_beste))
reihe$residuum_modell <- as.numeric(resid(fit_beste))
cat(sprintf("logistisch: %s\nRichards (b fest): %s\nbeste Periode %.1f Jahre, RSS %.4f\n",
    paste(round(coef(fit_log), 3), collapse = " "), paste(round(start_rich, 3), collapse = " "),
    beste_periode, min(scan$rss, na.rm = TRUE)))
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
