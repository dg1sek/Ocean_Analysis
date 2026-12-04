# funktionen_ssa.R -- SSA-Hilfen (Rssa): Korrelationsmatrix, Rekonstruktion, Periodenschaetzung.
# w-Korrelation: Maß, wie stark sich zwei SSA-Komponenten überlappen (0 = getrennt, 1 = nicht
# trennbar), als lange Tabelle.
wcor_tabelle <- function(ssa_objekt, n = 20) {
  m <- as.matrix(Rssa::wcor(ssa_objekt, groups = 1:n))
  expand.grid(komponente_1 = 1:n, komponente_2 = 1:n) |> dplyr::mutate(wcor_betrag = abs(as.vector(m)))
}
# Zeichnet die Korrelationsmatrix als Farbfeld.
plot_wcor <- function(tabelle, titel, untertitel = NULL, farbe = "blue") {
  ggplot2::ggplot(tabelle, ggplot2::aes(komponente_1, komponente_2,
      fill = wcor_betrag)) + ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient(low = "white", high = farbe, limits = c(0, 1)) +
    ggplot2::scale_x_continuous(breaks = 1:20,
        expand = c(0, 0)) + ggplot2::scale_y_continuous(breaks = 1:20, expand = c(0, 0)) +
    ggplot2::coord_fixed() + ggplot2::labs(title = titel, subtitle = untertitel, x = "Eigenvektor",
        y = "Eigenvektor", fill = "W-Cor") +
    ggplot2::theme_minimal() + ggplot2::theme(axis.text = ggplot2::element_text(size = 8),
        panel.grid = ggplot2::element_blank())
}
# Setzt aus den Komponenten jeder Gruppe wieder eine Zeitreihe zusammen (eine Spalte je Gruppe).
rekonstruktion_tabelle <- function(ssa_objekt, gruppen, zeit) {
  # gibt eine Tabelle: Zeit + eine Spalte je Gruppe
  rc <- Rssa::reconstruct(ssa_objekt, groups = gruppen)
  tibble::as_tibble(c(list(zeit_jahr = zeit), lapply(rc, as.numeric)))
}
# ESPRIT-Perioden je Gruppe in Monaten und Jahren; nur endliche, positive Perioden.
perioden_esprit <- function(ssa_objekt, gruppen) {
  # ESPRIT-Perioden je Gruppe, in Monaten und Jahren (nur endliche Perioden > 0)
  pe <- Rssa::parestimate(ssa_objekt, groups = gruppen, method = "esprit")
  purrr::imap(pe, function(p, name) tibble::tibble(gruppe = name, periode_monate = p$periods,
      modul = p$moduli, rate = p$rates)) |>
    purrr::list_rbind() |> dplyr::filter(is.finite(periode_monate),
        periode_monate > 0) |> dplyr::mutate(periode_jahre = periode_monate / 12)
}
