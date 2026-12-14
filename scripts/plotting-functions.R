save_figure <- function(name, plot, width, height) {
  dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(paste0("results/figures/", name, ".pdf"), plot,
                  width = width, height = height, bg = "white")
  ggplot2::ggsave(paste0("results/figures/", name, ".png"), plot,
                  device = ragg::agg_png, width = width, height = height, dpi = 300, bg = "white")
}
