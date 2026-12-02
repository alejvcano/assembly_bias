# Polymer model: Figures 1, 2 and S1. From the project root: Rscript code/run_all.R

source("code/00_setup.R")
source("code/01_assembly_index.R")
source("code/02_assembly_lookup.R")
source("code/03_model.R")
source("code/04_metrics.R")
source("code/05_run_simulations.R")
source("code/06_figures.R")
source("code/07_robustness.R")
source("code/08_concept_figure.R")

# 1. assembly indices of all binary strings up to L_max -------------------------
test_assembly_index()
lookup <- build_assembly_lookup(PAR$L_max,
                                file.path(dir_output, "assembly_lookup.rds"))
obj <- make_objects(lookup, PAR$target)

# 2. simulations ---------------------------------------------------------------
f_sim <- file.path(dir_output, "simulations.rds")
if (file.exists(f_sim)) {
  sim <- readRDS(f_sim)
} else {
  t0 <- Sys.time()
  sim <- run_sweep(obj, PAR)
  message(sprintf("Sweep done in %.1f min",
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  saveRDS(sim, f_sim)
}

# 3. summaries -----------------------------------------------------------------
runs <- summarise_runs(sim)
fwrite(runs, file.path(dir_output, "run_summary.csv"))

by_regime <- runs[, .(
  n_runs        = .N,
  A_median      = median(A),
  explor_median = median(explor_ratio),
  d_mean_a      = mean(delta_mean_a),
  d_mean_a_sd   = sd(delta_mean_a),
  decay_vs_a    = mean(decay_vs_a, na.rm = TRUE)
), by = .(regime, beta)]
fwrite(by_regime, file.path(dir_output, "summary_by_regime_beta.csv"))
print(by_regime)

# 4. figures 1 and 2 -------------------------------------------------------------
make_concept_figure(file.path(dir_figures, "fig1_concept.pdf"),
                    file.path(dir_figures, "fig1_concept.png"))
out <- make_figure(runs, sim, obj,
                   file.path(dir_figures, "fig2_toy_snapshot_vs_chase.pdf"),
                   file.path(dir_figures, "fig2_toy_snapshot_vs_chase.png"))
fwrite(runs[run_id %in% out$pair], file.path(dir_output, "matched_pair.csv"))

# 5. robustness, figure S1 -------------------------------------------------------
f_rob <- file.path(dir_output, "robustness.rds")
if (file.exists(f_rob)) {
  rob <- readRDS(f_rob)
} else {
  rob <- run_robustness(lookup, PAR)
  saveRDS(rob, f_rob)
}
fwrite(rob, file.path(dir_output, "robustness_runs.csv"))
make_robustness_figure(rob, runs,
                       file.path(dir_figures, "figS1_toy_robustness.pdf"),
                       file.path(dir_figures, "figS1_toy_robustness.png"))

writeLines(capture.output(sessionInfo()), file.path(dir_output, "sessionInfo.txt"))
