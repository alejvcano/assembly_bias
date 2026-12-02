# Figure 1. Two objects with n* = J / d at steady state and n(t) = n* exp(-d t) after
# formation stops. Arrival bias: J = (10, 1), d = (0.1, 0.1). Selection: J = (1, 1),
# d = (0.01, 0.1).

concept_scenarios <- function() {
  data.table(
    scenario = rep(c("Arrival bias", "Selection"), each = 2),
    object   = rep(c("object 1", "object 2"), 2),
    J        = c(10, 1, 1, 1),
    d        = c(0.1, 0.1, 0.01, 0.1)
  )[, n_star := J / d]
}

make_concept_figure <- function(file_pdf, file_png) {
  sc <- concept_scenarios()
  sc[, scenario := factor(scenario, levels = c("Arrival bias", "Selection"))]
  pal <- c("Arrival bias" = "#D1495B", "Selection" = "#2E86AB")

  # (A) flow diagram -------------------------------------------------------------
  box <- function(x, y, w, h, lab, fill = "white", size = 3)
    list(annotate("rect", xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2,
                  ymax = y + h / 2, fill = fill, colour = "grey30", linewidth = 0.4),
         annotate("text", x = x, y = y, label = lab, size = size, lineheight = 0.9))
  arr <- function(x1, x2, y, col = "grey30")
    annotate("segment", x = x1, xend = x2, y = y, yend = y, colour = col,
             linewidth = 0.7, arrow = arrow(length = unit(0.15, "cm"), type = "closed"))
  pa <- ggplot() +
    box(1, 1, 1.3, 0.8, "building\nblocks") +
    arr(1.7, 2.9, 1) +
    annotate("text", x = 2.3, y = 1.32, label = "formation\n(rate J)",
             size = 2.8, lineheight = 0.9) +
    box(3.7, 1, 1.4, 0.8, "copies of\nobject i (n)", fill = "grey95") +
    arr(4.45, 5.6, 1) +
    annotate("text", x = 5.0, y = 1.32, label = "loss\n(rate d per copy)", size = 3, lineheight = 0.9) +
    box(6.2, 1, 1.0, 0.8, "lost") +
    annotate("text", x = 2.3, y = 0.38, label = "arrival bias:\nraises J",
             colour = pal[["Arrival bias"]], size = 3, fontface = "bold", lineheight = 0.9) +
    annotate("text", x = 5.0, y = 0.38, label = "selection:\nlowers d",
             colour = pal[["Selection"]], size = 3, fontface = "bold", lineheight = 0.9) +
    annotate("text", x = 3.7, y = 1.85, size = 3.6,
             label = "Steady state:  n = J / d") +
    coord_cartesian(xlim = c(0.3, 6.8), ylim = c(0.05, 2.1)) +
    theme_void(base_size = 8) +
    theme(plot.tag = element_text(size = 10, face = "bold"))

  # (B) identical snapshots ------------------------------------------------------
  pb <- ggplot(sc, aes(object, n_star, fill = scenario)) +
    geom_col(width = 0.6) +
    facet_wrap(~ scenario) +
    scale_fill_manual(values = pal, guide = "none") +
    labs(x = NULL, y = "Copies at steady state") +
    theme_pnas()

  # (C) chase --------------------------------------------------------------------
  tt <- seq(0, 40, by = 0.5)
  ch <- sc[, .(t = tt, n = n_star * exp(-d * tt)), by = .(scenario, object)]
  ch <- ch[, .(share = n[object == "object 1"] / sum(n)), by = .(scenario, t)]
  pc <- ggplot(ch, aes(t, share, colour = scenario)) +
    geom_line(linewidth = 1) +
    scale_colour_manual(values = pal, name = NULL) +
    scale_y_continuous(limits = c(0.85, 1)) +
    labs(x = "Time after formation stops", y = "Share of copies that are object 1") +
    theme_pnas() +
    theme(legend.position = c(0.03, 0.97), legend.justification = c(0, 1))

  fig <- pa / (pb | pc) + plot_layout(heights = c(0.75, 1)) +
    plot_annotation(tag_levels = "A")
  save_fig(fig, file_pdf, file_png, height = 4.6)
  invisible(sc)
}
