# Polymer model. Each step: monomers flow in, candidate pairs drawn by mass action
# are joined (n_joins attempts, each succeeding with probability p_join), and each
# copy is lost with probability d_i. m is the number of initial units a polymer
# shares with the target, and h = exp(beta * m).
#   introduction  joins chosen with probability proportional to h(product)
#   selection     joins random, d_i = d0 / h
#   replication   joins random, loss uniform, each copy copies itself with
#                 probability rho_max * (1 - exp(-beta * m)) * (1 - P / K)

# ---- object table ------------------------------------------------------------
make_objects <- function(lookup, target) {
  s <- names(lookup)
  lcp <- vapply(s, function(x) {
    k <- 0L
    for (p in seq_len(nchar(x))) {
      if (substr(x, p, p) == substr(target, p, p)) k <- p else break
    }
    k
  }, integer(1), USE.NAMES = FALSE)
  len <- nchar(s)
  lcp[len == 1] <- 0L
  data.table(id = seq_along(s), s = s, len = len,
             a = as.integer(lookup), m = lcp)
}

# ---- one step of joining -----------------------------------------------------
join_step <- function(n, obj, regime, beta, P) {
  tot <- sum(n)
  if (tot < 2) return(n)
  K  <- length(n)
  nc <- P$cand_mult * P$n_joins
  i  <- sample.int(K, nc, replace = TRUE, prob = n)
  j  <- sample.int(K, nc, replace = TRUE, prob = n)
  ok <- obj$len[i] + obj$len[j] <= P$L_max
  i <- i[ok]; j <- j[ok]
  if (!length(i)) return(n)
  p  <- match(paste0(obj$s[i], obj$s[j]), obj$s)

  k <- min(P$n_joins, length(i))
  if (regime == "introduction" && beta > 0) {
    w   <- exp(beta * obj$m[p])
    pick <- sample.int(length(i), k, prob = w)
  } else {
    pick <- sample.int(length(i), k)
  }
  i <- i[pick]; j <- j[pick]; p <- p[pick]
  succ <- runif(k) < P$p_join
  i <- i[succ]; j <- j[succ]; p <- p[succ]
  if (!length(i)) return(n)

  # a join needs a remaining copy of each reactant
  r      <- as.vector(rbind(i, j))
  cumuse <- ave(r, r, FUN = seq_along)
  avail  <- cumuse <= n[r]
  keep   <- avail[c(TRUE, FALSE)] & avail[c(FALSE, TRUE)]
  i <- i[keep]; j <- j[keep]; p <- p[keep]

  n <- n - tabulate(c(i, j), K) + tabulate(p, K)
  n
}

decay_rates <- function(obj, regime, beta, P) {
  if (regime == "selection") P$d0 * exp(-beta * obj$m) else rep(P$d0, nrow(obj))
}

# ---- one run: burn-in to steady state, then a chase without inflow or joining --
run_model <- function(obj, regime, beta, P, seed) {
  set.seed(seed)
  K <- nrow(obj)
  n <- integer(K)
  d <- decay_rates(obj, regime, beta, P)

  rep_rate <- if (regime == "replication")
    P$rho_max * (1 - exp(-beta * obj$m)) else NULL
  poly <- obj$len >= 2
  replicate_step <- function(n) {
    cap <- max(0, 1 - sum(n[poly]) / P$K_cap)
    n + rbinom(K, n, rep_rate * cap)
  }

  for (t in seq_len(P$t_burn)) {
    n[1:2] <- n[1:2] + P$inflow
    n <- join_step(n, obj, regime, beta, P)
    if (!is.null(rep_rate)) n <- replicate_step(n)
    n <- n - rbinom(K, n, d)
  }
  n_ss <- n

  chase_t <- seq(0, P$t_chase, by = P$chase_every)
  chase   <- matrix(0L, K, length(chase_t))
  chase[, 1] <- n
  col <- 1L
  for (t in seq_len(P$t_chase)) {
    if (!is.null(rep_rate)) n <- replicate_step(n)
    n <- n - rbinom(K, n, d)
    if (t %% P$chase_every == 0) { col <- col + 1L; chase[, col] <- n }
  }
  list(n_ss = n_ss, chase = chase, chase_t = chase_t)
}
