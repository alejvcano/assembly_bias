# Robustness of the polymer model (Figure S1). Every run has an 80-step chase.
#   turnover     null model and arrival bias with slower uniform loss
#   replication  selection by differential reproduction
#   baseline     main regimes at the default loss rate, for the chase length
#   short        main regimes with polymers of at most 10 units

ROB <- list(
  t_burn  = 3000, t_chase = 80, chase_every = 2,
  chase_reads = c(20, 40, 80),
  rho_max = 0.06, K_cap = 8000,
  n_rep   = 4, seed = 20261129
)

robustness_design <- function() {
  d <- rbind(
    CJ(set = "turnover", regime = "null", beta = 0, d0 = c(0.025, 0.0125)),
    CJ(set = "turnover", regime = "introduction", beta = c(1, 3), d0 = c(0.025, 0.0125)),
    CJ(set = "replication", regime = "replication", beta = c(0.2, 0.3, 0.45, 0.6), d0 = 0.05),
    CJ(set = "baseline", regime = "null", beta = 0, d0 = 0.05),
    CJ(set = "baseline", regime = "introduction", beta = c(1, 3), d0 = 0.05),
    CJ(set = "baseline", regime = "selection", beta = c(0.3, 0.6), d0 = 0.05),
    CJ(set = "short", regime = "null", beta = 0, d0 = 0.05),
    CJ(set = "short", regime = "introduction", beta = c(1, 3), d0 = 0.05),
    CJ(set = "short", regime = "selection", beta = c(0.3, 0.6), d0 = 0.05)
  )
  d <- d[rep(seq_len(.N), each = ROB$n_rep)][, rep := seq_len(.N), by = .(set, regime, beta, d0)]
  d[, run_id := .I][, seed := ROB$seed + run_id]
  d
}

run_robustness <- function(lookup, P) {
  design <- robustness_design()
  obj12 <- make_objects(lookup, P$target)
  lk10  <- lookup[nchar(names(lookup)) <= 10]
  obj10 <- make_objects(lk10, substr(P$target, 1, 10))

  one <- function(k) {
    g <- design[k]
    Pk <- P
    Pk$t_burn <- ROB$t_burn; Pk$t_chase <- ROB$t_chase; Pk$chase_every <- ROB$chase_every
    Pk$d0 <- g$d0; Pk$rho_max <- ROB$rho_max; Pk$K_cap <- ROB$K_cap
    obj <- if (g$set == "short") obj10 else obj12
    Pk$L_max <- if (g$set == "short") 10 else P$L_max
    r <- run_model(obj, g$regime, g$beta, Pk, g$seed)
    poly <- obj$len >= 2
    mean_a <- function(x) sum(x[poly] * obj$a[poly]) / sum(x[poly])
    a0 <- mean_a(r$chase[, 1])
    dm <- vapply(ROB$chase_reads, function(tt) mean_a(r$chase[, r$chase_t == tt]) - a0, 0)
    cbind(g, snapshot_metrics(r$n_ss, obj),
          as.data.table(setNames(as.list(dm), paste0("d_mean_a_", ROB$chase_reads))))
  }
  rbindlist(parallel::mclapply(seq_len(nrow(design)), one,
                               mc.cores = P$n_cores, mc.set.seed = FALSE))
}

make_robustness_figure <- function(rob, runs_main, file_pdf, file_png) {
  rob <- copy(rob)
  cols <- c(REGIME_COLS, replication = "#6A4C93")
  labs_reg <- c(null = "Null model", introduction = "Arrival bias",
                selection = "Selection: differential persistence",
                replication = "Selection: differential reproduction")
  col_scale <- scale_colour_manual(values = cols, labels = labs_reg, name = NULL,
                                   drop = FALSE)

  # (A) assembly against the chase readout, main sweep + robustness runs
  main <- runs_main[, .(regime, beta, A, d = delta_mean_a, d0 = 0.05, set = "main sweep")]
  extra <- rob[set %in% c("turnover", "replication"),
               .(regime, beta, A, d = d_mean_a_40, d0, set)]
  both <- rbind(main, extra)
  both[, regime := factor(regime, levels = c(REGIMES, "replication"))]
  both[, kind := fifelse(set == "turnover", sprintf("Uniform loss, d0 = %s", d0),
                         "Default loss, d0 = 0.05")]
  both[, kind := factor(kind, levels = c("Default loss, d0 = 0.05",
                                         "Uniform loss, d0 = 0.025",
                                         "Uniform loss, d0 = 0.0125"))]
  pa <- ggplot(both, aes(A, d, colour = regime, shape = kind)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
    geom_point(size = 1.5, alpha = 0.8) +
    scale_x_log10() + col_scale +
    scale_shape_manual(values = c(16, 17, 15), name = NULL,
                       labels = c(expression("Default loss, "*d[0]*" = 0.05"),
                                  expression("Uniform loss, "*d[0]*" = 0.025"),
                                  expression("Uniform loss, "*d[0]*" = 0.0125"))) +
    labs(x = "Assembly, A", y = "Change in mean assembly index") +
    theme_pnas() + theme(legend.position = "right", legend.text = element_text(hjust = 0))

  # (B) chase length
  cl <- melt(rob[set == "baseline"], id.vars = c("run_id", "regime", "beta"),
             measure.vars = paste0("d_mean_a_", ROB$chase_reads),
             variable.name = "len", value.name = "d")
  cl[, len := as.integer(sub("d_mean_a_", "", len))]
  cl[, lab := paste(regime, beta)]
  cl[, regime := factor(regime, levels = c(REGIMES, "replication"))]
  pb <- ggplot(cl, aes(factor(len), d, colour = regime, group = lab)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
    stat_summary(fun = mean, geom = "line", linewidth = 0.5) +
    geom_point(position = position_jitter(width = 0.08, height = 0, seed = 1),
               size = 0.8, alpha = 0.6) +
    scale_colour_manual(values = cols, guide = "none") +
    labs(x = "Chase length (steps)", y = "Change in mean assembly index") +
    theme_pnas()

  # (C) maximum polymer length
  sh <- rob[set %in% c("baseline", "short")]
  sh[, cap := factor(fifelse(set == "short", "Up to 10 units", "Up to 12 units"),
                     levels = c("Up to 12 units", "Up to 10 units"))]
  sh[, regime := factor(regime, levels = c(REGIMES, "replication"))]
  pc <- ggplot(sh, aes(A, d_mean_a_40, colour = regime, shape = cap)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
    geom_point(size = 1.5, alpha = 0.8) + scale_x_log10() +
    scale_colour_manual(values = cols, guide = "none") +
    scale_shape_manual(values = c(16, 1), name = NULL) +
    labs(x = "Assembly, A", y = "Change in mean assembly index") +
    theme_pnas() +
    theme(legend.position = "bottom")

  fig <- pa / (pb | pc) + plot_layout(heights = c(1, 1)) +
    plot_annotation(tag_levels = "A")
  save_fig(fig, file_pdf, file_png, height = 5.6)
  invisible(fig)
}
