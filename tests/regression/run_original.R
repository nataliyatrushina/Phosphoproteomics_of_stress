# Runs the original scripts (extracted from git) in a prepared working folder.
# Called by run_regression.R; the working directory is the prepared folder.
#
# Arguments: mode ("run_all" or "venn"), path to helpers.R, summary output file.
# The original code is evaluated expression by expression without changes,
# except that calls to setwd() and install.packages() are skipped: setwd()
# requires RStudio, and no packages are installed during a test.

args <- commandArgs(trailingOnly = TRUE)
mode <- args[[1]]
source(args[[2]])
summary_file <- args[[3]]

eval_original <- function(file) {
  for (expr in parse(file, keep.source = FALSE)) {
    if (grepl("setwd\\(|install\\.packages\\(", paste(deparse(expr), collapse = " "))) next
    eval(expr, envir = globalenv())
  }
}

if (mode == "run_all") {
  summaries <- list()
  # run_all_experiments.R sources the main script once per experiment. The
  # main script is evaluated through eval_original(), and its plots are
  # summarised after each experiment.
  source <- function(file, ...) {
    if (basename(file) != "phosphoproteomics_PEAKS_Online.R") return(base::source(file, ...))
    eval_original(file)
    summaries[[exp_name]] <<- list(
      dataset = file.path(getwd(), output_dir, "Dataset_processesed_annotated_for_iGPS_and_KEA2_full.xlsx"),
      rds = summarise_rds_plots(output_dir),
      mt = summarise_ggplot(p_MT_groups),
      profile = summarise_ggplot(plot_phosphosites),
      heatmap = summarise_pheatmap(plot_pheatmap_standard)
    )
    invisible(NULL)
  }
  eval_original("run_all_experiments.R")
  saveRDS(summaries, summary_file)
} else if (mode == "venn") {
  eval_original("plot_venn_output_intersection_lists.R")
} else {
  stop("Unknown mode: ", mode)
}
