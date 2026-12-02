# Peptide sweep over regimes, strengths and replicates, scored as Jirasek et al.

PEP <- list(
  L_max     = 7,
  t_steps   = 600,
  inflow    = 1200,       # monomers per step
  n_joins   = 2500,       # condensation attempts per step
  cand_mult = 10L,        # candidate pairs = cand_mult * n_joins
  cand_mult_formation = 50L,  # larger pool so bond specificity can act
  p_join    = 0.5,
  h0        = 0.005,      # hydrolysis rate per bond per step
  d         = 0.012,      # dilution
  N_detect  = c(100, 200, 400, 700, 1000),
  n_rep     = 3,
  n_cores   = max(1, parallel::detectCores() - 1),
  seed      = 20261128
)

# amino-acid supply G:A:V:H:P (Jirasek et al., Table 1)
COMPOSITIONS <- list(
  equal       = c(20, 20, 20, 20, 20),
  `31:17:18:33:1`  = c(31, 17, 18, 33, 1),
  `32:16:15:31:6`  = c(32, 16, 15, 31, 6),
  `23:39:4:21:13`  = c(23, 39, 4, 21, 13)
)

peptide_design <- function(P) {
  d <- rbind(
    data.table(regime = "undirected",  comp = "equal", kappa = 0),
    data.table(regime = "composition", comp = names(COMPOSITIONS)[-1], kappa = 0),
    data.table(regime = "formation",   comp = "equal", kappa = c(1, 2, 4, 8)),
    data.table(regime = "persistence", comp = "equal", kappa = c(0.5, 1, 2)),
    data.table(regime = "enzyme",      comp = "equal", kappa = c(2, 4, 8))
  )
  d <- d[rep(seq_len(.N), each = P$n_rep)][, rep := seq_len(.N), by = .(regime, comp, kappa)]
  d[, run_id := .I][, seed := P$seed + run_id]
  d
}

run_peptide_sweep <- function(space, lk, P) {
  design <- peptide_design(P)
  one <- function(k) {
    g <- design[k]
    Pk <- P
    if (g$regime %in% c("formation", "enzyme")) Pk$cand_mult <- P$cand_mult_formation
    pi <- COMPOSITIONS[[g$comp]] / 100
    n <- run_peptides(space, g$regime, Pk, pi, g$kappa, g$seed)
    out <- rbindlist(lapply(P$N_detect, function(N) {
      s <- detect(n, space, N)
      cbind(g, detection = "top", N = N, mean_len = mean(nchar(s)), jirasek_metrics(s, lk))
    }))
    set.seed(g$seed + 1e6)
    out_w <- rbindlist(lapply(P$N_detect, function(N) {
      s <- detect_weighted(n, space, N)
      cbind(g, detection = "weighted", N = N, mean_len = mean(nchar(s)), jirasek_metrics(s, lk))
    }))
    out <- rbind(out, out_w)
    out[, n_polymer_types := sum(n > 0 & space$L >= 2)]
    out
  }
  rbindlist(parallel::mclapply(seq_len(nrow(design)), one,
                               mc.cores = P$n_cores, mc.set.seed = FALSE))
}
