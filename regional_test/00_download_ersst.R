# Download ERSSTv6 monthly SST (NOAA PSL, about 86 MB) into data/. Not stored in the repository.
# ---- Reihenfolge und Dateien (Stand 2026-12-04) ----------------------------------------
# Start: Rscript regional_test/00_download_ersst.R (Arbeitsordner egal, solange er innerhalb des Projekts liegt),
#        oder in RStudio *Source*. Pfade laufen über here::here(): Projektwurzel = Ordner mit der Datei .here
#        (oder .Rproj); das Paket 'here' muss installiert sein.
# Liest:   Internet (NOAA PSL)
# Erzeugt: data/ersst.v6.sst.mnmean.nc (86 MB)
# Vorher auszuführen: keine
# ------------------------------------------------------------------------------------
# Ordner data anlegen, falls es ihn noch nicht gibt (showWarnings = FALSE: keine Meldung, wenn er
# schon da ist).
dir.create(here::here("regional_test", "data"), showWarnings = FALSE)
# Die Datei wird nur heruntergeladen, wenn sie noch fehlt. Ein zweiter Aufruf lädt also nichts
# erneut.
# Die nächste Zeile (download.file) gehört zu diesem if. mode = "wb" = Binärdatei, nötig für
# .nc-Dateien.
if (!file.exists(here::here("regional_test", "data", "ersst.v6.sst.mnmean.nc")))
download.file("https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v6/sst.mnmean.nc",
    here::here("regional_test", "data", "ersst.v6.sst.mnmean.nc"), mode = "wb")
