# Figure 2.

lab_regime <- c(null = "Null model",
                introduction = "Arrival bias",
                selection = "Selection: differential persistence")
beta_name <- expression("Bias strength,"~beta)

# an arrival-bias run and the selection run closest to it in (log A, exploration ratio)
match_pair <- function(runs) {
  intro <- runs[regime == "introduction"]
  ref   <- intro[which.min(abs(log10(A) - median(log10(A))))]
  sel   <- runs[regime == "selection"]
  dist  <- sqrt(((log10(sel$A) - log10(ref$A)) / sd(log10(runs$A)))^2 +
                ((sel$explor_ratio - ref$explor_ratio) / sd(runs$explor_ratio))^2)
  nul   <- runs[regime == "null"][1]
  c(null = nul$run_id, introduction = ref$run_id,
    selection = sel$run_id[which.min(dist)])
}

make_figure <- function(runs, sim, obj, file_pdf, file_png) {
  runs[, regime := factor(regime, levels = REGIMES)]
  pair <- match_pair(runs)
  pair_dt <- data.table(regime = factor(names(pair), levels = REGIMES),
                        run_id = pair)
  col_scale <- scale_colour_manual(values = REGIME_COLS, labels = lab_regime,
                                   name = NULL, drop = FALSE)
  col_noleg <- scale_colour_manual(values = REGIME_COLS, guide = "none")
  size_scale <- scale_size_continuous(range = c(0.8, 2.6), name = beta_name,
                                      breaks = c(0.25, 1, 3))

  # (A) snapshot space ---------------------------------------------------------
  pa <- ggplot(runs, aes(explor_ratio, A, colour = regime)) +
    geom_point(aes(size = beta), alpha = 0.75) +
    geom_point(data = runs[run_id %in% pair], shape = 21, size = 3.2,
               stroke = 0.7, colour = "black") +
    scale_y_log10() + size_scale + col_scale +
    labs(x = "Exploration ratio", y = "Assembly, A") +
    theme_pnas()

  # (B) copies by assembly index, circled runs ---------------------------------
  cp <- merge(sim$copies[run_id %in% pair], pair_dt, by = "run_id")
  cp[, a := obj$a[id]]
  cp <- cp[obj$len[id] >= 2, .(copies = sum(n)), by = .(regime, a)]
  cp[, frac := copies / sum(copies), by = regime]
  pb <- ggplot(cp, aes(a, frac, colour = regime)) +
    geom_line(linewidth = 0.6) + geom_point(size = 1) +
    scale_y_log10() + col_noleg +
    labs(x = "Assembly index, a", y = "Share of polymer copies") +
    theme_pnas()

  # (C) chase trajectories ----------------------------------------------------
  ch <- merge(sim$chase, runs[, .(run_id, regime, beta)], by = "run_id")
  ch[, rel := mean_a - mean_a[t == 0], by = run_id]
  pc <- ggplot(ch, aes(t, rel, group = run_id, colour = regime)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
    geom_line(alpha = 0.18, linewidth = 0.3) +
    geom_line(data = ch[run_id %in% pair], linewidth = 0.9) +
    col_noleg +
    labs(x = "Steps after formation stops",
         y = "Change in mean assembly index") +
    theme_pnas()

  # (D) assembly against the chase readout -------------------------------------
  pd <- ggplot(runs, aes(A0, delta_mean_a, colour = regime)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
    geom_point(aes(size = beta), alpha = 0.75) +
    scale_x_log10() + size_scale + col_scale +
    labs(x = "Assembly, A", y = "Change in mean assembly index") +
    theme_pnas()

  # (E) per-polymer decay rates, runs with A in 20-60 (null: all) -------------
  band <- runs[(regime == "null") | (A0 >= 20 & A0 <= 60), run_id]
  sl <- merge(sim$slopes[run_id %in% band], runs[, .(run_id, regime)],
              by = "run_id")
  pe <- ggplot(sl, aes(regime, rate, colour = regime, fill = regime)) +
    geom_hline(yintercept = -log(1 - PAR$d0), linetype = 2, colour = "grey60") +
    geom_violin(alpha = 0.15, linewidth = 0.3, scale = "width") +
    geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1), alpha = 0.4, size = 0.5) +
    col_noleg + scale_fill_manual(values = REGIME_COLS, guide = "none") +
    scale_x_discrete(labels = c(null = "Null\nmodel", introduction = "Arrival\nbias",
                                selection = "Selection")) +
    labs(x = NULL, y = "Decay rate per step") +
    theme_pnas()

  fig <- wrap_plots(A = pa, B = pb, C = pc, D = pd, E = pe, F = guide_area(),
                    design = "ABC\nDEF") +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(legend.box = "vertical", legend.box.just = "left")

  save_fig(fig, file_pdf, file_png, height = 5)
  invisible(list(fig = fig, pair = pair))
}
