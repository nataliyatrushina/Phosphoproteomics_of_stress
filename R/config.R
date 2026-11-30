# Project configuration: project root, data folder, settings and experiments

# Find the project folder (the one containing experiment_config.yaml), starting
# from `start` and moving upwards. Used instead of setwd().
find_project_root <- function(start = getwd()) {
  dir <- normalizePath(start, winslash = "/", mustWork = TRUE)
  repeat {
    if (file.exists(file.path(dir, "experiment_config.yaml"))) return(dir)
    parent <- dirname(dir)
    if (identical(parent, dir)) {
      stop("Cannot find experiment_config.yaml in '", start, "' or any parent ",
           "folder. Set the working directory to the repository folder ",
           "(for example by opening it as an RStudio project).", call. = FALSE)
    }
    dir <- parent
  }
}

default_settings <- function() {
  list(
    pValue_cutoff = 0.05,       # significance threshold (PEAKS p-value)
    FC_cutoff = 2,              # fold-change threshold
    cutoff_present_sign = 60,   # volcano plots: larger -10lgP values drawn at the top edge
    cutoff_present_FC = 5,      # volcano plots: x-axis limit in log2 units
    profile_gene = "G3bp1",     # protein for the phosphosite profile and heatmap
    profile_length = NULL       # x-axis limit of the profile; NULL = from the data
  )
}

# Read experiment_config.yaml and resolve the data folder.
# The data folder is taken from the environment variable PHOSPHO_DATA_DIR if
# set, otherwise from `data_dir` in the configuration file. Relative paths are
# relative to the project root.
load_config <- function(root) {
  config <- yaml::read_yaml(file.path(root, "experiment_config.yaml"))
  data_dir <- Sys.getenv("PHOSPHO_DATA_DIR", unset = "")
  if (!nzchar(data_dir)) data_dir <- if (is.null(config$data_dir)) "." else config$data_dir
  if (!grepl("^([A-Za-z]:)?[/\\\\]", data_dir)) data_dir <- file.path(root, data_dir)
  config$data_dir <- normalizePath(data_dir, winslash = "/", mustWork = FALSE)
  config$root <- root
  config$settings <- utils::modifyList(default_settings(),
                                       if (is.null(config$settings)) list() else config$settings)
  config
}

# Accept an experiment name ("HS") or its condition folder name ("HS_phosph").
resolve_experiment <- function(config, choice) {
  if (choice %in% names(config$experiments)) return(choice)
  conditions <- vapply(config$experiments, `[[`, character(1), "condition")
  if (choice %in% conditions) return(names(conditions)[conditions == choice][1])
  stop("Unknown experiment '", choice, "'. Choose one of: ",
       paste(names(config$experiments), collapse = ", "), call. = FALSE)
}

condition_dir <- function(config, experiment) {
  file.path(config$data_dir, config$experiments[[experiment]]$condition)
}

has_data <- function(config, experiment) {
  file.exists(file.path(condition_dir(config, experiment), "lfq.peptides.csv"))
}

# Output folder, for example HS_phosph/output_0.05sign_2fold
output_dir_for <- function(config, experiment) {
  s <- config$settings
  file.path(condition_dir(config, experiment),
            paste0("output_", formatC(s$pValue_cutoff, digits = 2, format = "f"),
                   "sign_", as.character(s$FC_cutoff), "fold"))
}
