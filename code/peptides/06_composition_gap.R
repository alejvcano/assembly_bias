# Unequal amino-acid supply at four levels of polymerisation (Figure S2B); level 3
# is the default.

POLY_LEVELS <- data.table(
  level   = 1:4,
  inflow  = c(2000, 1500, 1200, 1000),
  n_joins = c(1500, 2000, 2500, 3000),
  h0      = c(0.010, 0.007, 0.005, 0.003),
  d       = c(0.020, 0.015, 0.012, 0.010)
)

run_composition_gap <- function(space, lk, P, n_rep = 2, N = c(400, 1000),
                                seed = 20261130) {
  design <- CJ(level = POLY_LEVELS$level, comp = names(COMPOSITIONS),
               rep = seq_len(n_rep))
  design[, run_id := .I][, seed := seed + run_id]
  one <- function(k) {
    g <- design[k]; lv <- POLY_LEVELS[level == g$level]
    Pk <- P
    Pk$inflow <- lv$inflow; Pk$n_joins <- lv$n_joins; Pk$h0 <- lv$h0; Pk$d <- lv$d
    regime <- if (g$comp == "equal") "undirected" else "composition"
    n <- run_peptides(space, regime, Pk, COMPOSITIONS[[g$comp]] / 100, 0, g$seed)
    rbindlist(lapply(N, function(Nd) {
      s <- detect(n, space, Nd)
      cbind(g, N = Nd, mean_len = mean(nchar(s)), jirasek_metrics(s, lk))
    }))
  }
  rbindlist(parallel::mclapply(seq_len(nrow(design)), one,
                               mc.cores = P$n_cores, mc.set.seed = FALSE))
}
