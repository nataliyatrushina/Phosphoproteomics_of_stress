# Helper functions shared by the regression runners and the comparison script

# Reduce a ggplot to comparable content: the computed layer data, the panel
# ranges and the labels. Text-label positions from ggrepel are computed at
# drawing time and are therefore not part of the comparison.
summarise_ggplot <- function(p) {
  if (is.null(p)) return(NULL)
  b <- ggplot2::ggplot_build(p)
  pp <- b$layout$panel_params[[1]]
  list(
    data = lapply(b$data, function(d) {
      d <- as.data.frame(d)
      d[order(names(d))]
    }),
    x_range = pp$x.range,
    y_range = pp$y.range,
    title = p$labels$title,
    labels = p$labels[order(names(p$labels))]
  )
}

# Reduce a pheatmap object to its row clustering
summarise_pheatmap <- function(ph) {
  if (is.null(ph)) return(NULL)
  list(labels = ph$tree_row$labels, order = ph$tree_row$order,
       height = ph$tree_row$height, merge = ph$tree_row$merge)
}

# Summaries of all saved .rds plots in an output folder
summarise_rds_plots <- function(output_dir) {
  files <- list.files(output_dir, pattern = "[.]rds$", full.names = TRUE)
  stats::setNames(lapply(files, function(f) summarise_ggplot(readRDS(f))), basename(files))
}
