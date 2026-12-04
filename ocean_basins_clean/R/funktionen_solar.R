# funktionen_solar.R -- Sonnenaktivitaet, Knoten (Minima) und sonnen-gekoppelter Trend.
# Sonnenflecken zu einer Monatsreihe der Strahlung (wie in Alfs Sun_power.R): Tageswerte, auf ein
# Tagesraster interpolieren, glatt anpassen (GAM), zu Monatsmitteln, in Gesamtstrahlung (TSI)
# umrechnen, Abweichung vom Mittel (SI).
solar_monatsreihe <- function(datei_sonnenflecken) {
  # Wie Sun_power.R: Tageswerte -> Spline -> negative-binomial GAM -> Monatsmittel -> TSI -> SI (Abweichung vom Mittel)
  sn <- read.csv2(datei_sonnenflecken, header = FALSE, dec = ".",
      col.names = c("year", "month", "day", "dec_date", "SN", "SN_err", "N_obs", "Nr_st"))
  sn$SN[sn$SN < 0] <- NA
  sn$zeit_monat <- sn$year + (sn$month - 1) / 12
  sn$zeit_tag   <- sn$zeit_monat + sn$day / 365.25
  gueltig <- sn[!is.na(sn$SN) & sn$SN > 0, ]
  sp  <- spline(x = gueltig$zeit_tag, y = gueltig$SN,
      xout = seq(gueltig$zeit_tag[1], tail(gueltig$zeit_tag, 1), by = 1 / 365.24))
  tag <- data.frame(zeit_tag = sp$x, sn_interpoliert = pmax(sp$y, 0))
  gam_fit <- mgcv::gam(sn_interpoliert ~ s(zeit_tag, k = 60), data = tag, family = mgcv::negbin(1), scale = 1)
  tag$sn_gam   <- exp(predict(gam_fit))
  tag$zeit_monat <- as.numeric(zoo::as.yearmon(tag$zeit_tag))
  monat <- aggregate(sn_gam ~ zeit_monat, tag, mean)
  a <- 1365.66
  b <- 0.0136
  c2 <- -0.0000076
  monat$TSI <- 1000 * (a + b * monat$sn_gam + c2 * monat$sn_gam^2) / a
  monat$SI  <- monat$TSI - mean(monat$TSI)
  monat
}
# Lokale Minima einer Reihe (Vorzeichen der Steigung wechselt von minus nach plus).
finde_minima <- function(x) which(diff(sign(diff(x))) == 2) + 1   # lokale Minima
solar_knoten <- function(solar_monat) solar_monat$zeit_monat[finde_minima(solar_monat$SI)]
# Kubischer Spline mit Knoten an den Sonnenminima, an die Anomalie angepasst. Alle Knoten wie im
# Original, auch die außerhalb des Datenbereichs.
solarer_trend <- function(zeit, anomalie, knoten) {
  # kubischer B-Spline mit Knoten an den Sonnenminima; ALLE Knoten wie im Original (auch die ausserhalb des Datenbereichs)
  as.numeric(predict(lm(anomalie ~ splines::bs(zeit, knots = knoten, degree = 3))))
}
