# Runs the refactored scripts on a copy of the synthetic data.
# Called by run_regression.R from the repository folder, with the environment
# variable PHOSPHO_DATA_DIR pointing to the copy.
#
# Arguments: path to helpers.R, summary output file, mode.
# Modes: "all"  - run_all_experiments.R and the Venn script, as configured;
#        "norm" - the HS experiment only, with norm_opt = "norm".

args <- commandArgs(trailingOnly = TRUE)
source(args[[1]])
summary_file <- args[[2]]
mode <- if (length(args) >= 3) args[[3]] else "all"

summarise_result <- function(r) list(
  dataset = file.path(r$output_dir, "Dataset_processesed_annotated_for_iGPS_and_KEA2_full.xlsx"),
  rds = summarise_rds_plots(r$output_dir),
  mt = summarise_ggplot(r$plots$volcano_plot_MTsystem),
  profile = summarise_ggplot(r$plots$phosphoprofile),
  heatmap = summarise_pheatmap(r$plots$pheatmap_standard)
)

if (mode == "all") {
  source("run_all_experiments.R")
  saveRDS(lapply(results, summarise_result), summary_file)
  source("Venn_diagrams/plot_venn_output_intersection_lists.R")
} else if (mode == "norm") {
  for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f)
  config <- load_config(getwd())
  config$experiments <- config$experiments["HS"]
  config$experiments$HS$norm_opt <- "norm"
  saveRDS(list(HS = summarise_result(run_experiment("HS", config))), summary_file)
} else {
  stop("Unknown mode: ", mode)
}
