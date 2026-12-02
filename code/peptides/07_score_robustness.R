# Formation regime with random bond scores that keep the ranking of preferences
#   P1: G (1) > A > V = H > P,  P2: A = V = P (1) > G = H,  P1': G = A (1) > V = H > P
# From the project root: Rscript code/peptides/07_score_robustness.R

source("code/00_setup.R")
source("code/peptides/01_jirasek_metrics.R")
source("code/peptides/02_peptide_model.R")
source("code/peptides/03_run_peptides.R")
N_SETS <- 12
lk    <- load_jirasek_lookup("data/jirasek2026/ma_lookup_gavhp.csv.gz")
space <- make_peptide_space(PEP$L_max)
set.seed(20261130)
score_sets <- lapply(seq_len(N_SETS), function(i) {
  a  <- runif(1, 0.3, 0.9); vh <- runif(1, 0.1, a); p1p <- runif(1, 0.005, 0.05)
  g2 <- runif(1, 0.2, 0.8); vh3 <- runif(1, 0.2, 0.8); p3 <- runif(1, 0.005, 0.05)
  list(P1  = c(G = 1, A = a, V = vh, H = vh, P = p1p),
       P2  = c(G = g2, A = 1, V = 1, H = g2, P = 1),
       P1p = c(G = 1, A = 1, V = vh3, H = vh3, P = p3))
})
design <- CJ(set = seq_len(N_SETS), kappa = c(2, 4))
one <- function(k) {
  g <- design[k]; SPEC <<- score_sets[[g$set]]
  Pk <- PEP; Pk$cand_mult <- PEP$cand_mult_formation
  n <- run_peptides(space, "formation", Pk, rep(0.2, 5), g$kappa, PEP$seed + 5000 + k)
  rbindlist(lapply(c(400, 1000), function(N) {
    s <- detect(n, space, N); cbind(g, N = N, jirasek_metrics(s, lk))
  }))
}
t0 <- Sys.time()
res <- rbindlist(parallel::mclapply(seq_len(nrow(design)), one, mc.cores = 2, mc.set.seed = FALSE))
fwrite(res, "output/peptides/score_robustness.csv")
fwrite(rbindlist(lapply(seq_along(score_sets), function(i)
  data.table(set = i, pos = rep(names(score_sets[[i]]), each = 5), aa = names(score_sets[[i]]$P1),
             score = unlist(score_sets[[i]])))), "output/peptides/score_robustness_sets.csv")
print(res[, .(ER_min = min(ER), ER_max = max(ER), div = mean(diversity)), by = .(kappa, N)])
message(sprintf("done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
