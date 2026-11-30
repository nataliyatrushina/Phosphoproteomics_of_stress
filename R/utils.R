# Shared helper functions

`%>%` <- magrittr::`%>%`

# Save a plot as SVG and, optionally, as an RDS object for later combination.
save_plot <- function(plot, file_stem, width, height, rds = FALSE) {
  ggplot2::ggsave(filename = paste0(file_stem, ".svg"), plot = plot,
                  width = width, height = height)
  if (rds) saveRDS(plot, file = paste0(file_stem, ".rds"))
  if (interactive()) print(plot)
  invisible(plot)
}
