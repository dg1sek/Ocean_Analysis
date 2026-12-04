# 11_export_proxies.R -- annual proxy records (from the NOAA NCEI files downloaded for the coral test) as one tidy CSV.
# Sign-corrected so that up = warm. Source loader: coral_test/A2_load.R (writes coral_test/out/records.rds).
# ---- Reihenfolge und Dateien (Stand 2026-12-04) ----------------------------------------
# Start: Rscript regional_test/11_export_proxies.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt),
#        oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here
#        (oder .Rproj); das Paket 'here' muss installiert sein.
# Liest:   coral_test/out/records.rds; coral_test/data/freund2019enso.txt
# Erzeugt: data/proxy_annual.csv
# Vorher auszuführen: coral_test/A2_load.R (die Ergebnisdatei data/proxy_annual.csv liegt schon im Repo)
# ------------------------------------------------------------------------------------
# Schutzzeile: die Korallen-Reihen müssen vorher mit coral_test/A2_load.R eingelesen worden sein.
if (!file.exists(here::here("coral_test", "out", "records.rds"))) stop("Datei fehlt: coral_test/out/records.rds -- zuerst coral_test/A2_load.R ausführen")
# Die eingelesenen Reihen (Liste R) aus dem Korallen-Test laden.
rec <- readRDS(here::here("coral_test", "out", "records.rds"))$R
# Auswahl: nur die Reihen, die innerhalb der untersuchten Regionen liegen.
keep <- c("DryTortugas_SST", "HonTre_SST", "Fiji_AB_d18O", "Amedee_SrCa", "Rarotonga_SrCa",
    "Ryukyu_SST", "Freund_NCT", "Wilson_N34_coral")
# Je Reihe eine Tabelle (Name, Ort, Messgröße, Jahr, Wert) bauen und alle untereinander kleben.
out <- do.call(rbind, lapply(keep, function(k) {
  r <- rec[[k]]
  data.frame(record = k, site = r$site, variable = r$var, year = r$df$year, value = r$df$x)
}))
# Zusätzlich die Warmpool-Reihe von Freund et al. 2019: Mittel der vier Jahreszeiten je Jahr, nur
# Jahre mit allen vier Werten (n >= 4).
d <- here::here("coral_test", "data")
x <- read.table(file.path(d, "freund2019enso.txt"), header = TRUE, sep = "\t", comment.char = "#",
    na.strings = c("NA", "-999"), quote = "", fill = TRUE)
m <- tapply(x$NWP, x$age_CE, mean)
n <- tapply(x$NWP, x$age_CE, length)
nw <- data.frame(record = "Freund_NWP", site = "composite",
    variable = "Nino Warm Pool index, mean of 4 seasons",
    year = as.integer(names(m))[n >= 4], value = as.numeric(m)[n >= 4])
# Alles zusammen als proxy_annual.csv speichern. Skript 12 liest diese Datei.
out <- rbind(out, nw)
write.csv(out, here::here("regional_test", "data", "proxy_annual.csv"), row.names = FALSE)
print(aggregate(year ~ record, out, function(y) paste(range(y), collapse = "-")))
