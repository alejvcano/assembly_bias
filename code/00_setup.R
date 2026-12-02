# Packages, paths and parameters of the polymer model. Run from the project root.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# ---- paths -------------------------------------------------------------------
dir_code    <- "code"
dir_figures <- "figures"
dir_output  <- "output"
dir_data    <- "data"
for (d in c(dir_figures, dir_output, dir_data))
  dir.create(d, showWarnings = FALSE)

# ---- model parameters --------------------------------------------------------
PAR <- list(
  L_max      = 12,                 # longest polymer
  target     = "ABBABAABBABA",     # arbitrary sequence the bias points to
  inflow     = 300,                # monomers of each type added per step
  n_joins    = 900,                # join attempts per step
  cand_mult  = 20L,                # candidate pairs drawn = cand_mult * n_joins
  p_join     = 0.5,                # probability an attempted join succeeds
  d0         = 0.05,               # baseline per-copy degradation per step
  t_burn     = 2000,               # steps to reach steady state
  t_chase    = 40,                 # steps after formation is switched off
  chase_every = 2,                 # record the chase every k steps
  # bias strengths; ranges differ because beta acts differently in each regime
  betas      = list(null         = 0,
                    introduction = c(0.25, 0.5, 1, 2, 3),
                    selection    = c(0.1, 0.2, 0.3, 0.4, 0.6)),
  n_rep      = 6,                  # replicates per regime x beta
  n_cores    = max(1, parallel::detectCores() - 1),
  seed       = 20261127
)

# ---- regimes -----------------------------------------------------------------
# null          formation and loss uniform
# introduction  formation favours target-like products (arrival bias), loss uniform
# selection     formation uniform, target-like polymers are lost more slowly
REGIMES <- c("null", "introduction", "selection")

REGIME_COLS <- c(null = "#8C8C8C", introduction = "#D1495B",
                 selection = "#2E86AB")

source(file.path(dir_code, "theme_pnas.R"))
