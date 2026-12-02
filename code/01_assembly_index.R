# Exact assembly index of strings: the minimum number of joins needed to build a
# string from its monomers, reusing anything already built (Sharma et al. 2023).
# Iterative-deepening search over sets of intermediate substrings, with two exact
# pruning rules: intermediates are added in (length, lexicographic) order, and with
# longest available string of length L at least ceiling(log2(n / L)) joins remain.

.ai_cache <- new.env(hash = TRUE, parent = emptyenv())

assembly_index_one <- function(s) {
  if (!is.null(.ai_cache[[s]])) return(.ai_cache[[s]])
  n <- nchar(s)
  if (n <= 1) { .ai_cache[[s]] <- 0L; return(0L) }

  # all distinct substrings, sorted by (length, lexicographic)
  subs <- unique(unlist(lapply(1:n, function(l)
    substring(s, 1:(n - l + 1), l:n))))
  len  <- nchar(subs)
  ord  <- order(len, subs)
  subs <- subs[ord]; len <- len[ord]
  m    <- length(subs)
  tgt  <- m

  # for every substring of length >= 2, list its splits as index pairs
  splits <- vector("list", m)
  for (k in which(len >= 2)) {
    u  <- subs[k]
    cut <- 1:(len[k] - 1)
    l  <- match(substring(u, 1, cut), subs)
    r  <- match(substring(u, cut + 1, len[k]), subs)
    splits[[k]] <- cbind(l, r)
  }

  avail <- len == 1
  can_make <- function(k) {
    sp <- splits[[k]]
    any(avail[sp[, 1]] & avail[sp[, 2]])
  }

  dfs <- function(depth_left, last, maxlen) {
    if (can_make(tgt)) return(TRUE)
    if (depth_left <= 1) return(FALSE)
    if (ceiling(log2(n / maxlen)) > depth_left) return(FALSE)
    if (last + 1 > tgt - 1) return(FALSE)
    for (k in (last + 1):(tgt - 1)) {
      if (avail[k] || len[k] < 2) next
      if (!can_make(k)) next
      avail[k] <<- TRUE
      ok <- dfs(depth_left - 1, k, max(maxlen, len[k]))
      avail[k] <<- FALSE
      if (ok) return(TRUE)
    }
    FALSE
  }

  a <- NA_integer_
  for (d in ceiling(log2(n)):(n - 1)) {
    if (dfs(d, 0L, 1L)) { a <- as.integer(d); break }
  }
  .ai_cache[[s]] <- a
  a
}

assembly_index <- function(x) {
  vapply(x, assembly_index_one, integer(1), USE.NAMES = FALSE)
}

# Known values, including abracadabra = 7 (Sharma et al. 2023).
test_assembly_index <- function() {
  stopifnot(
    assembly_index("A") == 0,
    assembly_index("AB") == 1,
    assembly_index("AAAA") == 2,
    assembly_index("AAAAAAAA") == 3,
    assembly_index("ABAB") == 2,
    assembly_index("abracadabra") == 7
  )
  invisible(TRUE)
}
