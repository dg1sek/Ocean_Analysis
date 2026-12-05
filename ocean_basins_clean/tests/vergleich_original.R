# vergleich_original.R -- fuehrt Alfs ORIGINAL-Skripte (Ocean_Basins, unveraendert bis auf das Einlesen der Daten) mit denselben
# Eingangsdaten aus und vergleicht die Zahlen mit dem aufgeraeumten Ablauf (out/01-03).
# Aufruf (Arbeitsordner egal, innerhalb des Projekts):  Rscript ocean_basins_clean/tests/vergleich_original.R  <Pfad zu Alfs Repo Ocean_Basins>  <Arbeitsordner fuer den Lauf>
# Argumente: Pfad zu Alfs Ocean_Basins und ein Ordner für den Lauf (dieser darf ausserhalb des Projekts liegen).
args <- commandArgs(TRUE)
# Schutzzeile: Ohne die beiden Argumente (Alfs Ocean_Basins, Arbeitsordner) kann der Vergleich nicht laufen.
if (length(args) < 2 || !dir.exists(args[1])) stop("Aufruf: Rscript ocean_basins_clean/tests/vergleich_original.R <Pfad zu Alfs Ocean_Basins> <Arbeitsordner>; der erste Ordner muss existieren")
alf <- normalizePath(args[1])
lauf <- args[2]
clean <- here::here("ocean_basins_clean")
daten <- Sys.getenv("OCEAN_DATEN", here::here("ocean_basins_clean", "data"))
# Alfs Original-Skripte in einen Arbeitsordner kopieren und dort unverändert (bis auf die
# Datenquelle) laufen lassen.
dir.create(lauf, recursive = TRUE, showWarnings = FALSE)
file.copy(file.path(alf, "Scripts"), lauf, recursive = TRUE)
dir.create(file.path(lauf, "data"))
dir.create(file.path(lauf, "Basin_figs"))
# --- einzige Aenderung: Datenquelle in Medi_anomaly.R (Raster-Stapel -> fertiges Regionalmittel; Sonnenreihe aus unserer 01-Datei)
# Einzige Änderung am Original: Statt des Raster-Stapels liest es das fertige Regionalmittel, und
# die Sonnenreihe kommt aus unserer Datei 01.
f <- file.path(lauf, "Scripts", "Medi_anomaly.R")
x <- readLines(f)
x <- x[!grepl("library\\(kableExtra\\)|global.data<-import_global.ocean\\(\\)", x)]
x <- sub("Medi_anomaly=region_ts\\(med_extent\\)",
    sprintf("rg <- read.csv('%s'); Medi_anomaly <- tibble(dt.mnth = rg$year + (rg$month - 1)/12, Anomaly = rg$MED)",
        normalizePath(file.path(daten, "regional_monthly_ersst.csv"))), x)
x <- sub("solar_mnthly=readRDS\\(.*$",
    sprintf("solar_mnthly <- (function(){ s <- readRDS('%s')$solar; data.frame(dt.mnth = s$zeit_monat, TSI = s$TSI) })() %%>%% mutate(SI=TSI-mean(TSI))",
        normalizePath(here::here("ocean_basins_clean", "out", "01_anomalie_solartrend.rds"))), x)
i <- grep("^solar_mnthly <- ", x)
if (grepl("^\\s*mutate\\(SI=TSI-mean\\(TSI\\)\\)",
    x[i + 1])) x <- x[-(i + 1)]   # Fortsetzungszeile des Originals entfernen
writeLines(x, f)
# In den Lauf-Ordner wechseln und Alfs Hauptskript ausführen.
setwd(lauf)
suppressMessages(library(tidyverse))
source("Scripts/Medi_residuals_ssa.decomposed.R")
orig <- list(resds.total = resds.total, p_value = p_value, per = lapply(per, function(p) p$periods),
    principal.comp = principal.comp, Pairs60.tbl = Pairs60.tbl, Pairs.tbl = Pairs.tbl,
    rss = sum(resid(m_75.8_trd.sol)^2), anomaly = Medi_anomaly$anomaly,
    trend.solar = Medi_anomaly$trend.solar, coef = coef(m_75.8_trd.sol), L_orig = L)
# Original-Ergebnisse speichern; vergleich_tabelle.R vergleicht sie mit den aufgeräumten.
saveRDS(orig, file.path(clean, "out", "04_original_lauf.rds"))
