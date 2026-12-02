# Measures of assembly theory computed on a snapshot of copy numbers.

# Assembly, A = sum_i e^{a_i} (n_i - 1) / N_T (Sharma et al. 2023)
assembly_A <- function(n, a) {
  keep <- n >= 1
  NT <- sum(n[keep])
  if (NT == 0) return(NA_real_)
  sum(exp(a[keep]) * (n[keep] - 1)) / NT
}

# Exploration ratio: distinct observed polymers divided by the distinct substrings
# (length >= 2) of the observed polymers
exploration_ratio <- function(n, obj, min_copies = 2) {
  obs <- obj$s[n >= min_copies & obj$len >= 2]
  if (!length(obs)) return(NA_real_)
  subs <- unique(unlist(lapply(obs, function(x) {
    L <- nchar(x)
    unlist(lapply(2:L, function(l) substring(x, 1:(L - l + 1), l:L)))
  })))
  length(obs) / length(subs)
}

snapshot_metrics <- function(n, obj) {
  poly <- obj$len >= 2 & n > 0
  data.table(
    A            = assembly_A(n, obj$a),
    explor_ratio = exploration_ratio(n, obj),
    mean_a       = weighted.mean(obj$a[poly], n[poly]),
    n_unique     = sum(n >= 2 & obj$len >= 2),
    max_a_obs    = max(c(0L, obj$a[n >= 2])),
    mass         = sum(n * obj$len)
  )
}

# Decay rate of each polymer during the chase: slope of log copy number on time
decay_slopes <- function(chase, chase_t, obj, min_start = 15) {
  idx <- which(chase[, 1] >= min_start & obj$len >= 2)
  rbindlist(lapply(idx, function(k) {
    y <- chase[k, ]; ok <- y > 0
    if (sum(ok) < 4) return(NULL)
    data.table(id = k, a = obj$a[k], m = obj$m[k], n0 = y[1],
               rate = -coef(lm(log(y[ok]) ~ chase_t[ok]))[2])
  }))
}
