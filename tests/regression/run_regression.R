# Regression test: the original scripts (git ref REGRESSION_REF, default "main")
# and the refactored scripts are run on the synthetic data, and their outputs
# are compared. Intended differences (bug fixes and new behaviour) are listed
# in `expected_differences` and reported separately.
#
# Usage, from the repository folder:
#   Rscript tests/regression/run_regression.R
# Requirements: git, and the packages of both the original and the refactored
# code (including limma, plotly, RColorBrewer, gghighlight, data.table, qpcR,
# rstudioapi and tidyverse for the original code).
# All files are written to tests/regression/work/ (ignored by git).

ref <- Sys.getenv("REGRESSION_REF", unset = "main")
root <- normalizePath(".", winslash = "/")
if (!file.exists(file.path(root, "experiment_config.yaml"))) stop("Run this script from the repository folder.")
reg_dir <- file.path(root, "tests", "regression")
helpers <- file.path(reg_dir, "helpers.R")
source(helpers)

work <- file.path(reg_dir, "work")
orig <- file.path(work, "original")
refac <- file.path(work, "refactored")
# Retried, because synchronised folders (for example OneDrive) can release
# emptied directories with a short delay.
# Remaining empty directories are removed deepest first.
for (attempt in 1:10) {
  unlink(work, recursive = TRUE)
  if (dir.exists(work)) {
    dirs <- list.dirs(work, recursive = TRUE)
    for (d in dirs[order(-nchar(dirs))]) unlink(d, recursive = TRUE)
  }
  # On Windows, unlink() can leave empty directories in synchronised folders;
  # the system command removes them reliably.
  if (dir.exists(work) && .Platform$OS.type == "windows") {
    system2("cmd", c("/c", "rmdir", "/s", "/q", shQuote(normalizePath(work, winslash = "\\"))),
            stdout = FALSE, stderr = FALSE)
  }
  if (!dir.exists(work)) break
  Sys.sleep(2)
}
if (dir.exists(work)) stop("Cannot remove ", work, "; close any program that uses it.")
dir.create(file.path(orig, "Venn_diagrams"), recursive = TRUE)
dir.create(refac, recursive = TRUE)

conditions <- c(HS = "HS_phosph", H2O2 = "H2O2_phosph", Arsenite = "Arsenite_phosph", DEX = "DEX_phosph")
rscript <- file.path(R.home("bin"), "Rscript")

# --- Preparation ------------------------------------------------------------ #

# Original code from git, written byte for byte
git_show <- function(path, dest) {
  status <- system2("git", c("show", paste0(ref, ":", path)), stdout = dest)
  if (status != 0) stop("git show ", ref, ":", path, " failed.")
}
git_show("phosphoproteomics_PEAKS_Online.R", file.path(orig, "phosphoproteomics_PEAKS_Online.R"))
git_show("phospho_functions.R", file.path(orig, "phospho_functions.R"))
git_show("run_all_experiments.R", file.path(orig, "run_all_experiments.R"))
git_show("Venn_diagrams/plot_venn_output_intersection_lists.R",
         file.path(orig, "Venn_diagrams", "plot_venn_output_intersection_lists.R"))
git_show("experiment_config.yaml", file.path(orig, "experiment_config.yaml"))
cfg <- yaml::read_yaml(file.path(orig, "experiment_config.yaml"))
stopifnot(setequal(names(cfg$experiments), names(conditions)))

# Identical copies of the synthetic input data for both runs
for (dest in c(orig, refac)) {
  for (cond in conditions) {
    dir.create(file.path(dest, cond))
    file.copy(list.files(file.path(root, "synthetic_data", cond), pattern = "^lfq.*[.]csv$", full.names = TRUE),
              file.path(dest, cond))
  }
  file.copy(file.path(root, "synthetic_data", c("Rat_SP_for_priority.txt", "knownSG_rat_orthologs.txt")), dest)
}

# Normalised branch (norm_opt = "norm"), HS only, in separate folders because
# the output file names do not depend on norm_opt for the annotated dataset.
# The pipeline reads the control and experiment group areas of the proteome
# from columns 16 and 17 of <dir_proteomics>/lfq.proteins.csv. No synthetic
# proteome export exists, so the synthetic HS protein table without its PTM
# column is used; this places the two group areas in columns 16 and 17.
orig_norm <- file.path(work, "original_norm")
refac_norm <- file.path(work, "refactored_norm")
proteome <- utils::read.csv(file.path(root, "synthetic_data", "HS_phosph", "lfq.proteins.csv"), check.names = FALSE)
proteome <- proteome[names(proteome) != "PTM"]
stopifnot(grepl("control_HS Area", names(proteome)[16]), grepl("^HS Area", names(proteome)[17]))
for (dest in c(orig_norm, refac_norm)) {
  dir.create(file.path(dest, "HS"), recursive = TRUE)
  dir.create(file.path(dest, "HS_phosph"))
  file.copy(list.files(file.path(refac, "HS_phosph"), full.names = TRUE), file.path(dest, "HS_phosph"))
  file.copy(file.path(refac, c("Rat_SP_for_priority.txt", "knownSG_rat_orthologs.txt")), dest)
  utils::write.csv(proteome, file.path(dest, "HS", "lfq.proteins.csv"), row.names = FALSE)
}
invisible(file.copy(file.path(orig, c("phosphoproteomics_PEAKS_Online.R", "phospho_functions.R", "run_all_experiments.R")),
                    orig_norm))
cfg_norm <- cfg
cfg_norm$experiments <- cfg$experiments["HS"]
cfg_norm$experiments$HS$norm_opt <- "norm"
yaml::write_yaml(cfg_norm, file.path(orig_norm, "experiment_config.yaml"))

# --- Runs ------------------------------------------------------------------- #

# The subprocess inherits the working directory and the environment variables.
# (The `env` argument of system2() is not supported on Windows.)
run_in <- function(dir, args, log, data_dir = NULL) {
  owd <- setwd(dir)
  on.exit(setwd(owd))
  if (!is.null(data_dir)) {
    Sys.setenv(PHOSPHO_DATA_DIR = data_dir)
    on.exit(Sys.unsetenv("PHOSPHO_DATA_DIR"), add = TRUE)
  }
  status <- system2(rscript, args, stdout = log, stderr = log)
  if (status != 0) stop("Run failed; see ", log)
}

cat("Running original code (", ref, ") ...\n", sep = "")
run_in(orig, c(file.path(reg_dir, "run_original.R"), "run_all", helpers, file.path(work, "summary_original.rds")),
       file.path(work, "log_original.txt"))
run_in(file.path(orig, "Venn_diagrams"), c(file.path(reg_dir, "run_original.R"), "venn", helpers, "-"),
       file.path(work, "log_original_venn.txt"))

cat("Running refactored code ...\n")
run_in(root, c(file.path(reg_dir, "run_refactored.R"), helpers, file.path(work, "summary_refactored.rds"), "all"),
       file.path(work, "log_refactored.txt"), data_dir = refac)

cat("Running the normalised branch (HS) ...\n")
run_in(orig_norm, c(file.path(reg_dir, "run_original.R"), "run_all", helpers, file.path(work, "summary_original_norm.rds")),
       file.path(work, "log_original_norm.txt"))
run_in(root, c(file.path(reg_dir, "run_refactored.R"), helpers, file.path(work, "summary_refactored_norm.rds"), "norm"),
       file.path(work, "log_refactored_norm.txt"), data_dir = refac_norm)

# --- Comparison ------------------------------------------------------------- #

# Intended differences. Each entry names a compared item and the reason.
expected_differences <- list(
  phosphoprofile = paste("Profile plot: title names the selected gene instead of 'MAP1B' (title not",
                         "displayed), and the x-axis ends at the last phosphosite rounded up to 50",
                         "residues instead of the fixed limit 466."),
  plots_selected_phosphoprofile.png = "Combined profile plot: follows from the profile change above.",
  venn_downregulated = "The Venn script now also produces the downregulated diagrams and tables.",
  welch = paste("Normalised branch: Welch's t-test is always used; the original chose between",
                "Welch's and Student's t-test with a Bartlett pre-test. Significance values,",
                "change classes and the plots that show them can therefore differ."),
  normalisation = paste("Normalised branch: control intensities are divided by the control protein",
                        "area and stress intensities by the stress protein area. The original divided",
                        "both groups by the same ratio, so the normalisation cancelled out. Fold",
                        "changes, significance values, change classes and all plots that show them",
                        "differ for peptides detected in all samples.")
)

results <- data.frame(item = character(), outcome = character(), stringsAsFactors = FALSE)
record <- function(item, same, expected_key = NULL) {
  outcome <- if (same) "identical" else if (!is.null(expected_key)) "EXPECTED DIFFERENCE" else "UNEXPECTED DIFFERENCE"
  results[nrow(results) + 1, ] <<- list(item, outcome)
}
md5 <- function(f) unname(tools::md5sum(f))
# all.equal() warns when compared vectors differ in length; the result is still FALSE
quiet_all_equal <- function(...) suppressWarnings(all.equal(...))

s_orig <- readRDS(file.path(work, "summary_original.rds"))
s_ref <- readRDS(file.path(work, "summary_refactored.rds"))

for (e in names(conditions)) {
  o <- s_orig[[e]]
  r <- s_ref[[e]]
  # Guard against comparing empty summaries
  stopifnot(length(o$rds) == 5, length(r$rds) == 5,
            !is.null(o$mt), !is.null(r$mt), !is.null(o$heatmap), !is.null(r$heatmap),
            !is.null(o$profile), !is.null(r$profile))
  out_o <- dirname(o$dataset)
  out_r <- dirname(r$dataset)
  record(paste(e, "output file names"), identical(sort(list.files(out_o)), sort(list.files(out_r))))
  record(paste(e, "annotated dataset (xlsx)"),
         isTRUE(quiet_all_equal(as.data.frame(readxl::read_excel(o$dataset)), as.data.frame(readxl::read_excel(r$dataset)))))
  for (name in names(o$rds)) {
    if (name == "not_norm_phosphoprofile.rds") next
    record(paste(e, sub("[.]rds$", "", name), "(plot content)"), isTRUE(quiet_all_equal(o$rds[[name]], r$rds[[name]])))
  }
  record(paste(e, "MT-system volcano plot (plot content)"), isTRUE(quiet_all_equal(o$mt, r$mt)))
  record(paste(e, "heatmap row clustering"), isTRUE(quiet_all_equal(o$heatmap, r$heatmap)))
  # Profile: data must be identical; title and x-axis range are intended changes
  record(paste(e, "phosphoprofile layer data"), isTRUE(quiet_all_equal(o$profile$data, r$profile$data)))
  record(paste(e, "phosphoprofile title and x-axis"),
         identical(o$profile[c("title", "x_range")], r$profile[c("title", "x_range")]), "phosphoprofile")
}

combined <- c("plots_volcano.png", "plots_volcano_cut.png", "plots_volcano_cut_selected.png",
              "plots_volcano_cut_G3bp1.png", "plots_selected_phosphoprofile.png")
for (f in combined) {
  record(paste("combined figure", f), md5(file.path(orig, f)) == md5(file.path(refac, f)),
         if (f %in% names(expected_differences)) f)
}

venn_o <- file.path(orig, "Venn_diagrams")
venn_r <- file.path(refac, "Venn_diagrams")
for (f in c("Intersections_SG_genes_upregulated.xlsx", "intersections_all_genes_upregulated.xlsx")) {
  record(paste("Venn table", f),
         isTRUE(quiet_all_equal(as.data.frame(readxl::read_excel(file.path(venn_o, f))),
                          as.data.frame(readxl::read_excel(file.path(venn_r, f))))))
}
for (f in c("plot_venn_SG_upregulated.png", "plot_venn_all_upregulated.png")) {
  record(paste("Venn figure", f), md5(file.path(venn_o, f)) == md5(file.path(venn_r, f)))
}
extra <- setdiff(list.files(venn_r), list.files(venn_o))
record(paste("Venn outputs only in refactored version:", paste(extra, collapse = ", ")),
       length(extra) == 0, "venn_downregulated")

# --- Normalised branch (HS) ---------------------------------------------------- #

o <- readRDS(file.path(work, "summary_original_norm.rds"))$HS
r <- readRDS(file.path(work, "summary_refactored_norm.rds"))$HS
stopifnot(length(o$rds) == 5, length(r$rds) == 5, !is.null(o$mt), !is.null(r$mt),
          !is.null(o$heatmap), !is.null(r$heatmap), !is.null(o$profile), !is.null(r$profile))
log_norm <- readLines(file.path(work, "log_original_norm.txt"), warn = FALSE)
original_test <- if (any(grepl("Unequal variances", log_norm))) "Welch's t-test" else
  if (any(grepl("Equal variances", log_norm))) "Student's t-test" else "unknown"
cat("Normalised branch: the Bartlett pre-test of the original selected", original_test, "\n")

record("norm HS output file names", identical(sort(list.files(dirname(o$dataset))), sort(list.files(dirname(r$dataset)))))
d_o <- as.data.frame(readxl::read_excel(o$dataset))
d_r <- as.data.frame(readxl::read_excel(r$dataset))
norm_cols <- c("FC", "logFC", "Significance_new", "Change")
record("norm HS annotated dataset, columns not affected by normalisation or test",
       isTRUE(quiet_all_equal(d_o[setdiff(names(d_o), norm_cols)], d_r[setdiff(names(d_r), norm_cols)])))
# Rows not re-tested (detected only in control or only under stress) are unchanged
unique_rows <- d_o$Detected != "In all samples"
record("norm HS fold changes and classes of peptides detected in one group only",
       isTRUE(quiet_all_equal(d_o[unique_rows, norm_cols], d_r[unique_rows, norm_cols], check.attributes = FALSE)))
record("norm HS fold changes, significance and classes of peptides detected in all samples",
       isTRUE(quiet_all_equal(d_o[!unique_rows, norm_cols], d_r[!unique_rows, norm_cols], check.attributes = FALSE)),
       "normalisation")
for (name in setdiff(names(o$rds), "norm_phosphoprofile.rds")) {
  record(paste("norm HS", sub("[.]rds$", "", name), "(plot content)"),
         isTRUE(quiet_all_equal(o$rds[[name]], r$rds[[name]])), "normalisation")
}
record("norm HS MT-system volcano plot (plot content)", isTRUE(quiet_all_equal(o$mt, r$mt)), "normalisation")
record("norm HS heatmap row clustering", isTRUE(quiet_all_equal(o$heatmap, r$heatmap)))
record("norm HS phosphoprofile layer data", isTRUE(quiet_all_equal(o$profile$data, r$profile$data)), "normalisation")
record("norm HS phosphoprofile title and x-axis",
       identical(o$profile[c("title", "x_range")], r$profile[c("title", "x_range")]), "phosphoprofile")

# --- Report ----------------------------------------------------------------- #

cat("\nRegression test: original (", ref, ") versus refactored code on the synthetic data\n\n", sep = "")
for (i in seq_len(nrow(results))) cat(sprintf("%-22s %s\n", results$outcome[i], results$item[i]))
cat("\nIntended differences:\n")
for (k in names(expected_differences)) cat("- ", expected_differences[[k]], "\n", sep = "")
n_bad <- sum(results$outcome == "UNEXPECTED DIFFERENCE")
cat(sprintf("\n%d items compared: %d identical, %d expected differences, %d unexpected differences.\n",
            nrow(results), sum(results$outcome == "identical"),
            sum(results$outcome == "EXPECTED DIFFERENCE"), n_bad))
if (n_bad > 0) quit(status = 1)
