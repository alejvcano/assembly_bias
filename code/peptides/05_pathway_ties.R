# Exploration ratio with alternative shortest pathways (Figure S3).

# A shortest pathway, as in 01_assembly_index.R but visiting substrings of equal
# length in random order. Returns the assembly index and the pathway nodes.
random_shortest_pathway <- function(s) {
  n <- nchar(s)
  if (n <= 1) return(list(a = 0L, nodes = character(0)))
  subs <- unique(unlist(lapply(1:n, function(l) substring(s, 1:(n - l + 1), l:n))))
  len  <- nchar(subs)
  ord  <- order(len, runif(length(subs)))
  subs <- subs[ord]; len <- len[ord]
  m <- length(subs); tgt <- which(subs == s)
  if (tgt != m) { subs <- c(subs[-tgt], s); len <- c(len[-tgt], n); tgt <- m }
  splits <- vector("list", m)
  for (k in which(len >= 2)) {
    u <- subs[k]; cut <- 1:(len[k] - 1)
    splits[[k]] <- cbind(match(substring(u, 1, cut), subs),
                         match(substring(u, cut + 1, len[k]), subs))
  }
  avail <- len == 1
  can_make <- function(k) { sp <- splits[[k]]; any(avail[sp[, 1]] & avail[sp[, 2]]) }
  found <- NULL
  dfs <- function(dl, last, maxlen) {
    if (can_make(tgt)) { found <<- c(subs[avail], s); return(TRUE) }
    if (dl <= 1) return(FALSE)
    if (ceiling(log2(n / maxlen)) > dl) return(FALSE)
    if (last + 1 > tgt - 1) return(FALSE)
    for (k in (last + 1):(tgt - 1)) {
      if (avail[k] || len[k] < 2 || !can_make(k)) next
      avail[k] <<- TRUE
      ok <- dfs(dl - 1, k, max(maxlen, len[k]))
      avail[k] <<- FALSE
      if (ok) return(TRUE)
    }
    FALSE
  }
  for (d in ceiling(log2(n)):(n - 1)) if (dfs(d, 0L, 1L))
    return(list(a = as.integer(d), nodes = found))
}

er_from_nodes <- function(seqs, node_lists) {
  length(seqs) / length(unique(unlist(node_lists)))
}

# Rerun chosen runs of the sweep (same seeds) and compare the exploration ratio on
# AssemblyGo pathways with n_draws sets of alternative pathways.
pathway_tie_analysis <- function(space, lk, P, picks, N, n_draws, seed) {
  design <- peptide_design(P)
  one <- function(k) {
    g <- design[regime == picks$regime[k] & comp == picks$comp[k] &
                  kappa == picks$kappa[k] & rep == 1]
    Pk <- P
    if (g$regime %in% c("formation", "enzyme")) Pk$cand_mult <- P$cand_mult_formation
    n <- run_peptides(space, g$regime, Pk, COMPOSITIONS[[g$comp]] / 100,
                      g$kappa, g$seed)
    s <- detect(n, space, N)
    hit <- lk[.(unique(s)), nomatch = NULL]
    s <- hit$sequence
    theirs <- jirasek_metrics(s, lk)
    set.seed(seed + k)
    draws <- lapply(seq_len(n_draws), function(i)
      lapply(s, function(x) random_shortest_pathway(x)))
    a_ok <- all(vapply(draws[[1]], `[[`, 0L, "a") == hit$assembly_index)
    er <- vapply(draws, function(d) er_from_nodes(s, lapply(d, `[[`, "nodes")), 0)
    data.table(regime = g$regime, comp = g$comp, kappa = g$kappa, N = N,
               diversity = length(s), ER_assemblygo = theirs$ER,
               draw = seq_len(n_draws), ER_draw = er, a_matches = a_ok)
  }
  rbindlist(parallel::mclapply(seq_len(nrow(picks)), one,
                               mc.cores = P$n_cores, mc.set.seed = FALSE))
}
