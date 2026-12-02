# Peptide model over G, A, V, H and P. Each step: amino acids flow in, candidate
# pairs drawn by mass action are joined, bonds are hydrolysed, and copies leave.
# The bond joining x and y has score s = s_P1 * s_P2 * s_P1' (last two residues of
# x, first residue of y); only the ranking of the scores comes from Jirasek et al.
#   undirected   no bias
#   composition  unequal amino-acid supply
#   formation    joins chosen with probability proportional to s^kappa
#   persistence  joins random, hydrolysis rate proportional to s^-kappa
#   enzyme       (protease regime) joins as in formation, hydrolysis rate
#                proportional to s^kappa

AA <- c("G", "A", "V", "H", "P")

SPEC <- list(
  P1  = c(G = 1.0, A = 0.4, V = 0.3, H = 0.3, P = 0.02),
  P2  = c(G = 0.5, A = 1.0, V = 1.0, H = 0.5, P = 1.0),
  P1p = c(G = 1.0, A = 1.0, V = 0.4, H = 0.4, P = 0.02)
)

# ---- integer encoding of all peptides up to L_max -----------------------------
# id = offset[L] + code + 1, code = base-5 digits (G = 0 ... P = 4)
make_peptide_space <- function(L_max) {
  offset <- c(0, cumsum(5^(1:L_max)))[1:L_max]
  L    <- rep(1:L_max, 5^(1:L_max))
  code <- unlist(lapply(1:L_max, function(l) 0:(5^l - 1)))
  digit <- function(code, L, pos) (code %/% 5^(L - pos)) %% 5   # pos 1..L
  seq_str <- vapply(seq_along(code), function(i)
    paste(AA[digit(code[i], L[i], 1:L[i]) + 1], collapse = ""), "")
  list(L_max = L_max, offset = offset, L = L, code = code, seq = seq_str,
       first = digit(code, L, 1) + 1,
       last  = code %% 5 + 1,
       last2 = ifelse(L >= 2, (code %/% 5) %% 5 + 1, NA_integer_),
       digit = digit)
}

pid <- function(space, L, code) space$offset[L] + code + 1

bond_score <- function(p1, p2, p1p) {      # residues as 1..5 (p2 may be NA)
  s2 <- ifelse(is.na(p2), 1, SPEC$P2[p2])
  SPEC$P1[p1] * s2 * SPEC$P1p[p1p]
}

# per-peptide hydrolysis: break probability and cumulative bond choice
hydrolysis_table <- function(space, regime, kappa, h0) {
  K <- length(space$L); Lm <- space$L_max
  rate <- matrix(0, K, Lm - 1)
  # normalised so that the mean hydrolysis rate is unchanged
  all_s <- as.vector(outer(outer(SPEC$P1, SPEC$P2), SPEC$P1p))
  norm  <- switch(regime, persistence = mean(all_s^(-kappa)),
                  enzyme = mean(all_s^kappa), 1)
  for (j in 1:(Lm - 1)) {
    ok <- space$L > j
    p1  <- space$digit(space$code[ok], space$L[ok], j) + 1
    p2  <- if (j >= 2) space$digit(space$code[ok], space$L[ok], j - 1) + 1 else NA
    p1p <- space$digit(space$code[ok], space$L[ok], j + 1) + 1
    r <- switch(regime,
                persistence = bond_score(p1, p2, p1p)^(-kappa) / norm,
                enzyme      = bond_score(p1, p2, p1p)^kappa / norm,
                1)
    rate[ok, j] <- h0 * r
  }
  tot <- rowSums(rate)
  list(p_break = 1 - exp(-tot),
       cumprob = t(apply(rate, 1, function(x) if (sum(x) > 0) cumsum(x) / sum(x) else x)))
}

# ---- one run ------------------------------------------------------------------
run_peptides <- function(space, regime, P, pi, kappa, seed) {
  set.seed(seed)
  K <- length(space$L)
  n <- integer(K)
  hyd <- hydrolysis_table(space, regime, kappa, P$h0)
  poly <- which(space$L >= 2)

  for (t in seq_len(P$t_steps)) {
    # 1. inflow
    n[1:5] <- n[1:5] + as.vector(rmultinom(1, P$inflow, pi))

    # 2. condensation
    nc <- P$cand_mult * P$n_joins
    i <- sample.int(K, nc, TRUE, prob = n); j <- sample.int(K, nc, TRUE, prob = n)
    ok <- space$L[i] + space$L[j] <= space$L_max
    i <- i[ok]; j <- j[ok]
    if (length(i)) {
      k <- min(P$n_joins, length(i))
      if (regime %in% c("formation", "enzyme") && kappa > 0) {
        w <- bond_score(space$last[i], space$last2[i], space$first[j])^kappa
        pick <- sample.int(length(i), k, prob = w)
      } else pick <- sample.int(length(i), k)
      i <- i[pick]; j <- j[pick]
      s <- runif(k) < P$p_join; i <- i[s]; j <- j[s]
      r <- as.vector(rbind(i, j)); cu <- ave(r, r, FUN = seq_along)
      av <- cu <= n[r]; keep <- av[c(TRUE, FALSE)] & av[c(FALSE, TRUE)]
      i <- i[keep]; j <- j[keep]
      prod <- pid(space, space$L[i] + space$L[j],
                  space$code[i] * 5^space$L[j] + space$code[j])
      n <- n - tabulate(c(i, j), K) + tabulate(prod, K)
    }

    # 3. hydrolysis
    nb <- rbinom(length(poly), n[poly], hyd$p_break[poly])
    if (sum(nb)) {
      ids <- rep(poly, nb)
      u <- runif(length(ids))
      b <- rowSums(u > hyd$cumprob[ids, , drop = FALSE]) + 1
      Lx <- space$L[ids]; cx <- space$code[ids]
      left  <- pid(space, b, cx %/% 5^(Lx - b))
      right <- pid(space, Lx - b, cx %% 5^(Lx - b))
      n <- n - tabulate(ids, K) + tabulate(c(left, right), K)
    }

    # 4. dilution
    n <- n - rbinom(K, n, P$d)
  }
  n
}

# ---- observed peptides: the N most abundant of length >= 2 ---------------------
detect <- function(n, space, N) {
  idx <- which(space$L >= 2 & n > 0)
  idx <- idx[order(-n[idx])][seq_len(min(N, length(idx)))]
  space$seq[idx]
}

# N distinct peptides drawn with probability proportional to abundance
detect_weighted <- function(n, space, N) {
  idx <- which(space$L >= 2 & n > 0)
  if (length(idx) <= N) return(space$seq[idx])
  space$seq[idx[sample.int(length(idx), N, prob = n[idx])]]
}
