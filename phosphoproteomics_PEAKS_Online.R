# title: "Phosphoproteomics script for PEAKS® Online output analysis"
# author: "Nataliya Trushina"
# date: "2026-01-15"

# ---------------------------------------------------------------------------- #
# --- Script description ----------------------------------------------------- #
# ---------------------------------------------------------------------------- #

# - Identify phosphopeptides in exported files from PEAKS.
# - Generate a detailed annotated table for these phosphopeptides.
# - Compare the presence of phosphopeptides in experimental and control samples.
# - Produce volcano plots based on predefined thresholds, a phosphosite profile
#   and a heatmap for one protein.
# Required inputs (per condition folder):
# - Exported PEAKS files: lfq.peptides.csv, lfq.proteins.csv and
#   lfq.protein-peptides.csv (for the start position).
#
# Usage (working directory = repository folder, for example the RStudio project):
#   source("phosphoproteomics_PEAKS_Online.R")                 # default experiment
#   Sys.setenv(EXPERIMENT_CHOICE = "H2O2"); source("phosphoproteomics_PEAKS_Online.R")
#   Rscript phosphoproteomics_PEAKS_Online.R H2O2
#
# Data folder, thresholds and experiments are set in experiment_config.yaml.
# The functions are in R/.

# ---------------------------------------------------------------------------- #
# --- Setup ------------------------------------------------------------------ #
# ---------------------------------------------------------------------------- #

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

# ---------------------------------------------------------------------------- #
# --- Experiment choice ------------------------------------------------------ #
# ---------------------------------------------------------------------------- #

# Choose experiment: "HS", "H2O2", "Arsenite", "DEX" (or the folder name, for example
# "HS_phosph"). Order of precedence: command-line argument, environment
# variable EXPERIMENT_CHOICE, default below.
default_experiment <- "HS"  # default experiment

args <- commandArgs(trailingOnly = TRUE)
experiment_choice <- if (length(args) >= 1) args[[1]] else
  Sys.getenv("EXPERIMENT_CHOICE", unset = default_experiment)
experiment_choice <- resolve_experiment(config, experiment_choice)

# ---------------------------------------------------------------------------- #
# --- Analysis --------------------------------------------------------------- #
# ---------------------------------------------------------------------------- #

cat("Experiment:", experiment_choice, "\nData folder:", config$data_dir, "\n")
result <- run_experiment(experiment_choice, config)
cat("Outputs written to", result$output_dir, "\n")
