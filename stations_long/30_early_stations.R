# 30_early_stations.R -- PREREG_stations_long_part2.md (E1, E2 + Sensitivitaet). Arbeitsordner = stations_long.
source("R/alf_tools.R"); set.seed(2026)
e02 <- readRDS("../ocean_basins_clean/out/02_richards_harmonisch.rds"); P0 <- e02$beste_periode; w0 <- 2*pi/P0
tstar <- (atan2(e02$koeffizienten[["beta"]], e02$koeffizienten[["alpha"]]) / w0) %% P0
anom_annual <- function(L) {  # L: year, month, t -> Jahreswert (Anomalie gg. Monatsmittel 1901-2000, >=10 Monate)
  ok <- L$year >= 1901 & L$year <= 2000; cl <- tapply(L$t[ok], L$month[ok], mean)
  L$a <- L$t - cl[as.character(L$month)]; n <- tapply(L$a, L$year, length); m <- tapply(L$a, L$year, mean)
  data.frame(year = as.integer(names(m)), y = as.numeric(m))[n[names(m)] >= 10, ]
}
G <- read.csv("out/01_qcu_long.csv")
dB <- anom_annual(G[G$id == "NLM00006260", c("year","month","t")]); pD <- anom_annual(G[G$id == "ITE00115588", c("year","month","t")])
up <- read.table("data/uppsala/x/uppsala_tm_1722_2025.dat", skip = 0, comment.char = "", fill = TRUE, stringsAsFactors = FALSE,
                 col.names = c("year","month","day","obs","corr","id"), colClasses = "character")
up <- up[grepl("^[0-9]{4}$", up$year), ]; up[] <- lapply(up, function(z) suppressWarnings(as.numeric(z)))
upm <- function(col) { u <- up[!is.na(up[[col]]), ]; k <- paste(u$year, u$month)
  d <- aggregate(u[[col]], list(year = u$year, month = u$month), function(z) c(m = mean(z), n = length(z)))
  d <- data.frame(year = d$year, month = d$month, t = d$x[, "m"], n = d$x[, "n"]); anom_annual(d[d$n >= 20, c("year","month","t")]) }
uO <- upm("obs"); uC <- upm("corr")
cet <- read.csv("out/10_CET_annual.csv")
comp <- function(lst, from, to, minst = 2) { w <- do.call(rbind, lapply(lst, function(d) d[d$year >= from & d$year <= to, ]))
  a <- aggregate(y ~ year, w, function(z) c(m = mean(z), n = length(z))); d <- data.frame(year = a$year, y = a$y[, "m"], nst = a$y[, "n"]); d[d$nst >= minst, ] }
fixed_c <- function(y, t) { n <- length(y); tt <- (t - mean(t))/(diff(range(t))/2); Xt <- cbind(1, tt); r0 <- resid(lm.fit(Xt, y)); phi <- sum(r0[-1]*r0[-n])/sum(r0^2)
  pw <- function(M) rbind(M[1, , drop = FALSE]*sqrt(1 - phi^2), M[-1, , drop = FALSE] - phi*M[-n, , drop = FALSE])
  lm.fit(cbind(pw(Xt), pw(cbind(cos(2*pi*(t - tstar)/P0)))), pw(matrix(y)))$coefficients[3] }
d2 <- function(D, label, nsim = 5000) { y <- (D$y - mean(D$y))/sd(D$y); t <- D$year; n <- length(y); tt <- (t - mean(t))/(diff(range(t))/2)
  r <- resid(lm.fit(cbind(1, tt), y)); phi <- sum(r[-1]*r[-n])/sum(r^2); sdi <- sd(r)*sqrt(1 - phi^2); obs <- fixed_c(y, t); fit <- y - r
  nc <- replicate(nsim, abs(fixed_c(fit + as.numeric(stats::filter(rnorm(n + 100, 0, sdi), phi, method = "recursive"))[-(1:100)], t)))
  data.frame(what = label, from = min(t), to = max(t), n = n, c_sd = round(obs, 3), sign = ifelse(obs > 0, "warm", "cold"), p = round(mean(nc >= abs(obs)), 4)) }
cat("Alfs Linie: Periode", P0, " t* =", round(tstar, 1), "\n\nUppsala Jahre:", range(uO$year), " n =", nrow(uO), "\n")
E <- comp(list(dB, pD, uO), 1725, 1860); cat("E 1725-1860: n =", nrow(E), " Stationen/Jahr min", min(E$nst), "\n\n")
out <- rbind(d2(E, "E1  E (De Bilt+Padova+Uppsala obs) 1725-1860"))
cat("== E1 (vorab festgelegt) ==\n"); print(out, row.names = FALSE)
cat("\n== E2 Vorzeichen (deskriptiv) ==\n"); print(rbind(d2(cet[cet$year <= 1743, ], "CET 1659-1743", 2000), d2(E, "E 1725-1860", 2000))[, c("what","c_sd","sign")], row.names = FALSE)
cat("\n== Sensitivitaet / Einzelreihen (ohne Regel, 2000 Ziehungen) ==\n")
S <- list(d2(comp(list(dB, pD, uC), 1725, 1860), "E with Uppsala corrected (col 5)", 2000), d2(comp(list(dB, pD), 1725, 1860), "E without Uppsala", 2000),
          d2(comp(list(dB, pD, uO), 1725, 1900), "E 1725-1900", 2000), d2(uO[uO$year >= 1725 & uO$year <= 1860, ], "Uppsala obs alone 1725-1860", 2000),
          d2(dB[dB$year >= 1725 & dB$year <= 1860, ], "De Bilt alone 1725-1860", 2000), d2(pD[pD$year >= 1725 & pD$year <= 1860, ], "Padova alone 1725-1860", 2000),
          d2(cet[cet$year >= 1725 & cet$year <= 1860, ], "CET alone 1725-1860", 2000))
print(do.call(rbind, S), row.names = FALSE)
write.csv(E, "out/30_E_composite.csv", row.names = FALSE)
