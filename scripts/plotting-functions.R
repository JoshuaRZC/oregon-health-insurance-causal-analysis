# Export the same plot as a PDF and a white-background 300 DPI PNG.
save_figure <- function(name, plot, width, height, directory = "results/figures") {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(directory, paste0(name, ".pdf")), plot,
                  width = width, height = height, bg = "white")
  ggplot2::ggsave(file.path(directory, paste0(name, ".png")), plot,
                  device = ragg::agg_png, width = width, height = height, dpi = 300, bg = "white")
}
