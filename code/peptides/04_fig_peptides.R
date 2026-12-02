# Figures 3, S2 and S3.

PEP_COLS <- c(undirected = "#8C8C8C", composition = "#E69F00",
              formation = "#D1495B", persistence = "#2E86AB", enzyme = "#6A4C93")
PEP_LABS <- c(undirected  = "No bias",
              composition = "Arrival bias: unequal amino-acid supply",
              formation   = "Arrival bias: bond formation",
              persistence = "Selection: differential persistence",
              enzyme      = "Protease: favoured bonds form and break more often")
PEP_SHORT <- c(undirected = "No bias", composition = "Unequal supply",
               formation = "Bond formation", persistence = "Persistence",
               enzyme = "Protease")

target_bands <- function(targets) {
  tg <- targets[, .(role, er_lo = er_last_mean - er_last_sd,
                    er_hi = er_last_mean + er_last_sd)]
  band <- tg[, .(er_lo = min(er_lo), er_hi = max(er_hi)), by = role]
  band[, role_lab := c(undirected = "Non-selective (CDI)",
                       composition_bias = "CDI, unequal supply",
                       directed = "Proteases")[role]]
  band
}

# tick labels with kappa as a Greek letter (plotmath)
strength_labels <- function(x) {
  parse(text = ifelse(grepl("^kappa=", x), sub("^kappa=", "kappa==", x),
                      paste0('"', ifelse(x == "-", "", x), '"')))
}

make_peptide_figure <- function(res, targets, file_pdf, file_png) {
  res <- res[detection == "top"]
  res[, regime := factor(regime, levels = names(PEP_COLS))]
  res[, strength := fifelse(regime == "composition", comp,
                            fifelse(regime %in% c("formation", "persistence", "enzyme"),
                                    paste0("kappa=", kappa), "-"))]
  band <- target_bands(targets)
  col_leg <- scale_colour_manual(values = PEP_COLS, labels = PEP_LABS, name = NULL,
                                 drop = FALSE,
                                 guide = guide_legend(nrow = 2, byrow = TRUE))
  col_noleg <- scale_colour_manual(values = PEP_COLS, guide = "none")

  # (A) exploration ratio vs number of peptides observed ------------------------
  agg <- res[, .(ER = mean(ER), div = mean(diversity)), by = .(regime, strength, N)]
  pa <- ggplot() +
    geom_rect(data = band, aes(xmin = -Inf, xmax = Inf, ymin = er_lo, ymax = er_hi),
              fill = "grey85", alpha = 0.6) +
    geom_line(data = agg, aes(div, ER, colour = regime,
                              group = interaction(regime, strength)), linewidth = 0.5) +
    geom_point(data = agg, aes(div, ER, colour = regime), size = 0.7) +
    col_leg + coord_cartesian(ylim = c(0.35, 1)) +
    labs(x = "Distinct peptides observed", y = "Exploration ratio") +
    theme_pnas()

  # (B) ensemble assembly vs number of peptides observed -----------------------
  aggA <- res[, .(A = mean(A), div = mean(diversity)), by = .(regime, strength, N)]
  pb <- ggplot(aggA, aes(div, A, colour = regime, group = interaction(regime, strength))) +
    geom_line(linewidth = 0.5) + geom_point(size = 0.7) + col_noleg +
    labs(x = "Distinct peptides observed", y = expression("Ensemble assembly, "*A[E])) +
    theme_pnas()

  # (C) scoring coverage -----------------------------------------------------------
  cov <- res[, .(miss = mean(n_missing / (diversity + n_missing))), by = .(regime, N)]
  pc <- ggplot(cov, aes(N, 100 * miss, colour = regime)) +
    geom_line(linewidth = 0.5) + geom_point(size = 0.7) + col_noleg +
    labs(x = "Most abundant peptides observed, N",
         y = "Peptides not scored (%)") +
    theme_pnas()

  # (D) each replicate, 400 and 1,000 most abundant peptides ---------------------
  sub <- res[N %in% c(400, 1000)]
  sub[, Nlab := factor(paste0("Top ", formatC(N, big.mark = ",", format = "d"), " peptides"),
                       levels = c("Top 1,000 peptides", "Top 400 peptides"))]
  sub[, strength := factor(strength, levels = c("-", sort(unique(sub$comp[sub$regime == "composition"])),
                                                paste0("kappa=", sort(unique(sub$kappa[sub$kappa > 0])))))]
  pd <- ggplot(sub, aes(strength, ER, colour = regime)) +
    geom_rect(data = band, aes(xmin = -Inf, xmax = Inf, ymin = er_lo, ymax = er_hi),
              inherit.aes = FALSE, fill = "grey85", alpha = 0.6) +
    geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1),
               size = 0.9, alpha = 0.8) +
    facet_grid(Nlab ~ regime, scales = "free_x", space = "free_x",
               labeller = labeller(regime = PEP_SHORT)) +
    scale_x_discrete(labels = strength_labels) + col_noleg +
    labs(x = NULL, y = "Exploration ratio") +
    theme_pnas() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))

  fig <- (pa | pb | pc) / pd / guide_area() +
    plot_layout(heights = c(1, 1.25, 0.22), guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom")
  save_fig(fig, file_pdf, file_png, height = 6.6)
  invisible(fig)
}

# ---- Figure S3 --------------------------------------------------------------------
make_ties_figure <- function(ties, targets, file_pdf, file_png) {
  band <- target_bands(targets)
  ties <- copy(ties)
  ties[, lab := fifelse(regime == "undirected", "No bias",
                 fifelse(regime == "composition", paste0("Unequal supply|", comp),
                         paste0(PEP_SHORT[regime], "|kappa==", kappa)))]
  lv <- unique(ties[order(match(regime, names(PEP_COLS)), kappa), lab])
  ties[, lab := factor(lab, levels = lv)]
  ties[, regime := factor(regime, levels = names(PEP_COLS))]
  ag <- unique(ties[, .(lab, regime, ER_assemblygo, diversity)])
  two_line <- function(x) parse(text = ifelse(
    grepl("\\|", x),
    sprintf('atop("%s", %s)', sub("\\|.*", "", x),
            ifelse(grepl("kappa", x), sub(".*\\|", "", x),
                   paste0('"', sub(".*\\|", "", x), '"'))),
    paste0('"', x, '"')))

  pa <- ggplot(ties, aes(lab, ER_draw, colour = regime)) +
    geom_rect(data = band, aes(xmin = -Inf, xmax = Inf, ymin = er_lo, ymax = er_hi),
              inherit.aes = FALSE, fill = "grey85", alpha = 0.6) +
    geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1), size = 0.8, alpha = 0.6) +
    geom_point(data = ag, aes(lab, ER_assemblygo), shape = 23, size = 2.2,
               fill = "white", colour = "black", stroke = 0.6) +
    scale_colour_manual(values = PEP_COLS, guide = "none") +
    scale_x_discrete(labels = two_line) +
    labs(x = NULL, y = "Exploration ratio") +
    theme_pnas()

  sp <- ties[, .(lo = min(ER_draw), hi = max(ER_draw), ago = ER_assemblygo[1]),
             by = .(lab, regime)]
  sp[, range_all := pmax(hi, ago) - pmin(lo, ago)]
  und_last <- targets[role == "undirected" & type == "CDI_aq", er_last_mean]
  meas <- data.table(
    what = factor(c("Non-selective minus protease reactions",
                    "Equal minus unequal supply (CDI)"),
                  levels = c("Non-selective minus protease reactions",
                             "Equal minus unequal supply (CDI)")),
    val  = c(und_last - mean(targets[role == "directed", er_last_mean]),
             und_last - mean(targets[role == "composition_bias", er_last_mean])))
  pb <- ggplot(sp, aes(lab, range_all, fill = regime)) +
    geom_col(width = 0.6) +
    geom_hline(data = meas, aes(yintercept = val, linetype = what), colour = "black",
               linewidth = 0.4) +
    scale_fill_manual(values = PEP_COLS, guide = "none") +
    scale_linetype_manual(values = c(1, 2), name = "Measured difference") +
    scale_x_discrete(labels = two_line) +
    labs(x = NULL, y = "Range of exploration ratio") +
    theme_pnas() +
    theme(legend.position = "bottom")

  fig <- (pa / pb) + plot_annotation(tag_levels = "A")
  save_fig(fig, file_pdf, file_png, height = 5.2)
  invisible(sp)
}

# ---- Figure S2 --------------------------------------------------------------------
make_peptide_supp_figure <- function(res, gap, targets, file_pdf, file_png) {
  band <- target_bands(targets)
  w <- res[, .(ER = mean(ER), div = mean(diversity)),
           by = .(detection, regime, comp, kappa, N)]
  w[, regime := factor(regime, levels = names(PEP_COLS))]
  w[, grp := paste(regime, comp, kappa)]
  w[, detection := factor(detection, levels = c("top", "weighted"),
                          labels = c("N most abundant peptides",
                                     "N peptides drawn in proportion to abundance"))]
  pa <- ggplot() +
    geom_rect(data = band, aes(xmin = -Inf, xmax = Inf, ymin = er_lo, ymax = er_hi),
              fill = "grey85", alpha = 0.6) +
    geom_line(data = w, aes(div, ER, colour = regime, group = grp), linewidth = 0.5) +
    geom_point(data = w, aes(div, ER, colour = regime), size = 0.7) +
    facet_wrap(~ detection) +
    scale_colour_manual(values = PEP_COLS, labels = PEP_LABS, name = NULL,
                        guide = guide_legend(nrow = 2, byrow = TRUE)) +
    labs(x = "Distinct peptides observed", y = "Exploration ratio") +
    theme_pnas() + theme(legend.position = "bottom")

  und <- gap[comp == "equal", .(level, rep, N, ER_und = ER)]
  dg <- merge(gap[comp != "equal"], und, by = c("level", "rep", "N"))
  dg[, dER := ER - ER_und]
  dg[, miss := 100 * n_missing / (diversity + n_missing)]
  meas <- mean(targets[role == "composition_bias", er_last_mean]) -
    targets[role == "undirected" & type == "CDI_aq", er_last_mean]
  sm <- dg[, .(dER = mean(dER), miss = mean(miss)), by = .(level, N, comp)]
  dg[, Nlab := factor(paste0("Top ", formatC(N, big.mark = ",", format = "d"), " peptides"),
                      levels = c("Top 1,000 peptides", "Top 400 peptides"))]
  pb <- ggplot(dg, aes(factor(level), dER, colour = comp)) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_hline(yintercept = meas, linetype = 2) +
    geom_point(position = position_dodge(width = 0.5), size = 1.2) +
    facet_wrap(~ Nlab) +
    scale_colour_manual(values = c("#E69F00", "#B8860B", "#8B5A00"),
                        name = "Supply, G:A:V:H:P") +
    labs(x = "Polymerisation level (3 = default)",
         y = "Difference in exploration ratio,\nunequal minus equal supply") +
    theme_pnas() + theme(legend.position = "right")
  fig <- pa / pb + plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = "A")
  save_fig(fig, file_pdf, file_png, height = 6.2)
  invisible(sm)
}
