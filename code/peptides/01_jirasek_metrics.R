# Exploration ratio (ER) and ensemble assembly (A) as computed by Jirasek et al. (2026),
# github.com/croningp/peptide_selection: ER = distinct observed peptides / distinct
# nodes of their AssemblyGo pathways, A = mean of exp(assembly index). Pathways are
# taken from their table and never replaced by ours.

load_jirasek_lookup <- function(file = "data/jirasek2026/ma_lookup_gavhp.csv.gz") {
  lk <- fread(file, colClasses = c("character", "integer", "character"))
  setkey(lk, sequence)
  lk
}

# Peptides absent from the table are counted (n_missing) and excluded.
jirasek_metrics <- function(seqs, lk) {
  u   <- unique(seqs)
  hit <- lk[.(u), nomatch = NULL]
  nodes <- unique(unlist(strsplit(hit[assembly_index > 0, nodes], "|",
                                  fixed = TRUE)))
  data.table(
    diversity  = nrow(hit),
    n_missing  = length(u) - nrow(hit),
    ER         = if (length(nodes)) nrow(hit) / length(nodes) else NA_real_,
    A          = mean(exp(hit$assembly_index)),
    max_MA     = max(hit$assembly_index)
  )
}
