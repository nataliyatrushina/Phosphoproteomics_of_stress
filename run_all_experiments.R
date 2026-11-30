# Run the main analysis for every experiment in experiment_config.yaml and
# combine the saved plots across experiments.
# Experiments without a data folder (for example DEX) are skipped.
#
# Usage (working directory = repository folder):
#   source("run_all_experiments.R")   or   Rscript run_all_experiments.R

root <- local({
  dir <- normalizePath(getwd(), winslash = "/")
  while (!file.exists(file.path(dir, "experiment_config.yaml"))) {
    if (dirname(dir) == dir) stop("Run this script from the repository folder.")
    dir <- dirname(dir)
  }
  dir
})
for (f in list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE)) source(f)

config <- load_config(root)
experiment_names <- names(config$experiments)

available <- Filter(function(e) has_data(config, e), experiment_names)
for (exp_name in setdiff(experiment_names, available)) {
  message("Skipping ", exp_name, ": no data in ", condition_dir(config, exp_name))
}

results <- list()
for (exp_name in available) {
  cat("\nRunning experiment:", exp_name, "\n")
  results[[exp_name]] <- run_experiment(exp_name, config)
}

# ---------------------------------------------------------------------------- #
# --- Combined plots ------------------------------------------------------------ #
# ---------------------------------------------------------------------------- #

# Combine the saved <norm_opt>_<name>.rds plots of all available experiments
combine_plots <- function(name, filename, width, height, ...) {
  plots <- list()
  for (exp_name in available) {
    rds <- file.path(output_dir_for(config, exp_name),
                     paste0(config$experiments[[exp_name]]$norm_opt, "_", name, ".rds"))
    if (file.exists(rds)) plots[[exp_name]] <- readRDS(rds)
  }
  if (length(plots) == 0) return(invisible(NULL))
  plots_all <- patchwork::wrap_plots(plots, ...)
  ggplot2::ggsave(filename = file.path(config$data_dir, filename), plot = plots_all,
                  width = width, height = height)
  invisible(plots_all)
}

combine_plots("volcano_plot", "plots_volcano.png", width = 10, height = 8)
combine_plots("volcano_plot_cut", "plots_volcano_cut.png", width = 10, height = 8)
combine_plots("volcano_plot_cut_selected", "plots_volcano_cut_selected.png", width = 10, height = 8)
combine_plots("phosphoprofile", "plots_selected_phosphoprofile.png", width = 8, height = 8, ncol = 1)
combine_plots(paste0("volcano_plot_cut_", config$settings$profile_gene),
              paste0("plots_volcano_cut_", config$settings$profile_gene, ".png"),
              width = 10, height = 8)
