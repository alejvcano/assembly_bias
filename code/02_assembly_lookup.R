# Assembly index of every binary string up to L_max, computed once per class of
# strings related by reversal (ABB, BBA) or relabelling (ABB, BAA).

build_assembly_lookup <- function(L_max, file) {
  if (file.exists(file)) return(readRDS(file))

  all_str <- unlist(lapply(1:L_max, function(L) {
    g <- as.matrix(expand.grid(rep(list(c("A", "B")), L),
                               stringsAsFactors = FALSE))
    apply(g, 1, paste, collapse = "")
  }))

  rev_str  <- function(x) vapply(strsplit(x, ""), function(v)
    paste(rev(v), collapse = ""), "")
  swap_str <- function(x) chartr("AB", "BA", x)

  canon <- pmin(all_str, rev_str(all_str),
                swap_str(all_str), swap_str(rev_str(all_str)))
  reps  <- unique(canon)

  message(sprintf("Assembly index for %d canonical strings (of %d) ...",
                  length(reps), length(all_str)))
  t0 <- Sys.time()
  a_rep <- assembly_index(reps)
  message(sprintf("  done in %.1f min",
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  lookup <- setNames(a_rep[match(canon, reps)], all_str)
  saveRDS(lookup, file)
  lookup
}
