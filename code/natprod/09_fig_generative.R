# Figure 4.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
source("code/theme_pnas.R")
COLS <- c(PubChem = "#E66100", COCONUT = "#5D3A9B")
LABS <- c(PubChem = "PubChem bonds", COCONUT = "Natural-product bonds")
d <- fread("output/natprod/generative_summary.csv")
gen <- d[source == "Random"]; real <- d[source == "Real" & Bond %between% c(10, 40)]
col_s <- scale_colour_manual(values = COLS, labels = LABS, name = "Random molecules with")
fill_s <- scale_fill_manual(values = COLS, guide = "none")

pa <- ggplot() +
  geom_abline(slope = 1, intercept = -1, linetype = 3, colour = "grey60") +
  geom_ribbon(data = gen, aes(Bond, ymin = q25, ymax = q75, fill = chemistry), alpha = 0.18) +
  geom_line(data = gen, aes(Bond, mean, colour = chemistry), linewidth = 0.8) +
  geom_point(data = gen, aes(Bond, mean, colour = chemistry), size = 1.6) +
  geom_line(data = real, aes(Bond, mean, colour = chemistry), linewidth = 0.5, linetype = "22") +
  col_s + fill_s + coord_cartesian(ylim = c(0, 30)) +
  labs(x = "Number of bonds", y = "Molecular assembly index") +
  theme_pnas() + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1))

pb <- ggplot() +
  geom_line(data = gen, aes(Bond, 100 * frac_thr, colour = chemistry, linetype = "Random molecules"), linewidth = 0.8) +
  geom_point(data = gen, aes(Bond, 100 * frac_thr, colour = chemistry), size = 1.6) +
  geom_line(data = real, aes(Bond, 100 * frac_thr, colour = chemistry, linetype = "Real molecules"), linewidth = 0.5) +
  scale_linetype_manual(values = c("Random molecules" = "solid", "Real molecules" = "22"), name = NULL) +
  col_s + guides(colour = "none", linetype = guide_legend(override.aes = list(colour = "grey30"))) +
  labs(x = "Number of bonds", y = "Molecules with assembly index of 15 or more (%)") +
  theme_pnas() + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1), legend.key.width = unit(0.8, "cm"))

fig <- (pa | pb) + plot_annotation(tag_levels = "A")
save_fig(fig, "figures/fig4_generative.pdf", "figures/fig4_generative.png", height = 3.2)
