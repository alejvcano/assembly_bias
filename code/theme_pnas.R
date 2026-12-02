# Figure style: no titles, capital panel letters, full text width (7 in), 8 pt text.

FIG_W <- 7

theme_pnas <- function(base_size = 8) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title    = element_blank(),
      plot.subtitle = element_blank(),
      plot.tag      = element_text(size = base_size + 2, face = "bold"),
      axis.text     = element_text(size = base_size - 1, colour = "black"),
      axis.title    = element_text(size = base_size),
      strip.background = element_blank(),
      strip.text    = element_text(size = base_size, face = "bold"),
      legend.text   = element_text(size = base_size - 1),
      legend.title  = element_text(size = base_size - 1),
      legend.key.size = unit(0.35, "cm"),
      legend.background = element_blank()
    )
}

save_fig <- function(p, file_pdf, file_png, height) {
  ggsave(file_pdf, p, width = FIG_W, height = height)
  ggsave(file_png, p, width = FIG_W, height = height, dpi = 300)
}
