# Figure S4.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
source("code/theme_pnas.R")
SET_COLS <- c(PubChem = "#E66100", COCONUT = "#5D3A9B")
SET_LTY <- c(PubChem = "dashed", COCONUT = "solid")
SET_LABS <- c(PubChem = "PubChem", COCONUT = "Natural products (COCONUT)")
col_s <- scale_colour_manual(values = SET_COLS, labels = SET_LABS, name = NULL)
fill_s <- scale_fill_manual(values = SET_COLS, labels = SET_LABS, name = NULL)
lty_s <- scale_linetype_manual(values = SET_LTY, labels = SET_LABS, name = NULL)

# (A) assembly index against size
mb <- fread("output/natprod/ma_by_bond.csv")[bond >= 5 & bond <= 47]
pa <- ggplot(mb, aes(bond, q50, colour = set, fill = set)) +
  geom_abline(slope = 1, intercept = -1, linetype = 2, colour = "grey60") +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.18, colour = NA) +
  geom_line(aes(linetype = set), linewidth = 0.7) + col_s + fill_s + lty_s +
  coord_cartesian(ylim = c(0, 30)) +
  labs(x = "Number of bonds", y = "Molecular assembly index") +
  theme_pnas() + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1))

# (B) number of bond types against size
bt <- fread("output/natprod/bondtypes_by_size.csv")[Bond >= 5 & Bond <= 47]
pb <- ggplot(bt, aes(Bond, n_bond_types, colour = set, linetype = set)) +
  geom_line(linewidth = 0.7) + col_s + lty_s +
  labs(x = "Number of bonds", y = "Distinct bond types per molecule") +
  theme_pnas() + theme(legend.position = "none")

# (C) assembly index against number of bond types, at three sizes
vb <- fread("output/natprod/ma_by_bondtypes.csv")
vb[, size_lab := factor(paste(Bond, "bonds"), levels = paste(c(20, 30, 40), "bonds"))]
pc <- ggplot(vb, aes(n_bond_types, mean, colour = set, shape = size_lab, group = interaction(set, size_lab))) +
  geom_line(aes(linetype = set), linewidth = 0.6) + geom_point(size = 1.5) + col_s + lty_s +
  scale_shape_manual(values = c(16, 17, 15), name = NULL) +
  guides(colour = "none", linetype = "none") +
  labs(x = "Distinct bond types", y = "Mean molecular assembly index") +
  theme_pnas() + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1))

# (D) deficit of natural products after matching on size and vocabulary
md <- fread("output/natprod/matched_deficits.csv")[min_n == 20 & model != "+ repeated fragments"]
md[, model := factor(model, levels = c("Bonds", "+ bond types", "+ elements"),
                     labels = c("Bonds", "Bonds and\nbond types", "Bonds, bond\ntypes, elements"))]
pd_ <- ggplot(md, aes(model, deficit, fill = subset)) +
  geom_col(position = position_dodge(0.75), width = 0.7, colour = "#5D3A9B", linewidth = 0.6) +
  geom_errorbar(aes(ymin = deficit - ci, ymax = deficit + ci), position = position_dodge(0.75), width = 0.15) +
  scale_fill_manual(values = c("#5D3A9B", "white"), name = NULL,
                    labels = c("All natural products", "C, N and O only")) +
  labs(x = "PubChem molecules matched on", y = "Assembly deficit of natural products") +
  theme_pnas() + theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1))

fig <- (pa | pb) / (pc | pd_) + plot_annotation(tag_levels = "A")
save_fig(fig, "figures/figS4_natural_products.pdf", "figures/figS4_natural_products.png", height = 5.4)
