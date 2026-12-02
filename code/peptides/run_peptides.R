# Peptide model: Figures 3, S2 and S3. From the project root:
# Rscript code/peptides/run_peptides.R

source("code/00_setup.R")
source("code/peptides/01_jirasek_metrics.R")
source("code/peptides/02_peptide_model.R")
source("code/peptides/03_run_peptides.R")
source("code/peptides/04_fig_peptides.R")
source("code/peptides/05_pathway_ties.R")
source("code/peptides/06_composition_gap.R")

dir_out_pep <- file.path(dir_output, "peptides")
dir.create(dir_out_pep, showWarnings = FALSE)

lk      <- load_jirasek_lookup("data/jirasek2026/ma_lookup_gavhp.csv.gz")
targets <- fread("data/jirasek2026/table1_targets.csv")
space   <- make_peptide_space(PEP$L_max)

cached <- function(file, expr) {
  if (file.exists(file)) return(fread(file))
  t0 <- Sys.time(); x <- expr
  message(sprintf("%s done in %.1f min", basename(file),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  fwrite(x, file); x
}

# 1. main sweep ------------------------------------------------------------------
res <- cached(file.path(dir_out_pep, "peptide_sweep.csv"),
              run_peptide_sweep(space, lk, PEP))

summ <- res[, .(ER_mean = mean(ER), ER_min = min(ER), ER_max = max(ER),
                A_mean = mean(A), diversity = mean(diversity),
                pct_missing = 100 * mean(n_missing / (diversity + n_missing)),
                mean_len = mean(mean_len)),
            by = .(detection, regime, comp, kappa, N)]
fwrite(summ, file.path(dir_out_pep, "peptide_summary.csv"))

# 2. alternative shortest pathways ------------------------------------------------
picks <- data.table(regime = c("undirected", "composition", "formation",
                               "persistence", "enzyme"),
                    comp   = c("equal", "31:17:18:33:1", "equal", "equal", "equal"),
                    kappa  = c(0, 0, 4, 1, 4))
ties <- cached(file.path(dir_out_pep, "pathway_ties.csv"),
               pathway_tie_analysis(space, lk, PEP, picks, N = 400,
                                    n_draws = 20, seed = 20261201))

# 3. unequal supply and polymerisation -------------------------------------------
gap <- cached(file.path(dir_out_pep, "composition_gap.csv"),
              run_composition_gap(space, lk, PEP))

# 4. figures ---------------------------------------------------------------------
make_peptide_figure(res, targets,
                    file.path(dir_figures, "fig3_peptides_arrival_bias.pdf"),
                    file.path(dir_figures, "fig3_peptides_arrival_bias.png"))
sp <- make_ties_figure(ties, targets,
                       file.path(dir_figures, "figS3_pathway_ties.pdf"),
                       file.path(dir_figures, "figS3_pathway_ties.png"))
fwrite(sp, file.path(dir_out_pep, "pathway_ties_summary.csv"))
sm <- make_peptide_supp_figure(res, gap, targets,
                               file.path(dir_figures, "figS2_peptides_detection_composition.pdf"),
                               file.path(dir_figures, "figS2_peptides_detection_composition.png"))
fwrite(sm, file.path(dir_out_pep, "composition_gap_summary.csv"))
