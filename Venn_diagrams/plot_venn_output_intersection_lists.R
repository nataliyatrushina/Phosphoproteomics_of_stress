# Venn diagrams of regulated genes across experiments, and the gene lists of
# every intersection. Uses the Dataset_*.xlsx outputs of the main analysis;
# run_all_experiments.R must be run first. Conditions without results are skipped.
#
# Usage (working directory = repository folder or this folder):
#   source("Venn_diagrams/plot_venn_output_intersection_lists.R")
# Outputs are written to <data folder>/Venn_diagrams/.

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
regulations <- c("upregulated", "downregulated")

out_dir <- file.path(config$data_dir, "Venn_diagrams")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------- #

list_filenames <- list.files(path = config$data_dir, pattern = "Dataset_processesed_annotated_for_iGPS_and_KEA2_full.xlsx",
                             recursive = TRUE, full.names = TRUE)
list_filenames <- list_filenames[!grepl("archive", list_filenames)]

genes_keep <- normalise_gene_names(readr::read_lines(file.path(config$data_dir, "knownSG_rat_orthologs.txt")))

# Venn diagram and intersection table for one set of results
plot_venn <- function(dat, regulation, plot_name, table_name, save_svg) {
  # Conditions with results, in the order of experiment_config.yaml
  experiment_names <- intersect(names(config$experiments), unique(dat$Condition))
  for (e in setdiff(names(config$experiments), experiment_names)) {
    message("Venn diagram: skipping ", e, " (no results)")
  }

  dat_wide <- dat %>%
    dplyr::group_by(Condition) %>%
    dplyr::mutate(row_number_bygroup = 1:dplyr::n()) %>%
    tidyr::spread(Condition, Gene)
  dat_wide <- subset(dat_wide, select = -c(row_number_bygroup))

  dat_wide_for_plot <- dat_wide %>%
    dplyr::select(dplyr::all_of(experiment_names)) %>%
    dplyr::distinct(dplyr::across(dplyr::all_of(experiment_names)))  # required for correct counts

  # Colours of the conditions shown; muted for downregulated
  col_exp <- unlist(lapply(config$experiments[experiment_names], function(x) x$col_exp))
  cbp <- grDevices::colorRampPalette(col_exp)(length(experiment_names))
  cbp <- if (regulation == "downregulated") scales::muted(cbp) else cbp

  gene_sets <- lapply(as.list(dat_wide_for_plot), function(x) x[!is.na(x)])

  venn_plot <- ggvenn::ggvenn(
    gene_sets,
    fill_color = cbp,
    stroke_size = 0.5,
    set_name_size = 4
  ) + ggplot2::theme(panel.background = ggplot2::element_rect(fill = "white"))
  if (interactive()) print(venn_plot)
  ggplot2::ggsave(filename = file.path(out_dir, paste0(plot_name, ".png")), plot = venn_plot, width = 8, height = 8)
  if (save_svg) ggplot2::ggsave(filename = file.path(out_dir, paste0(plot_name, ".svg")), plot = venn_plot, width = 8, height = 8)

  ItemsList <- gplots::venn(gene_sets, show.plot = FALSE)
  intersections <- attributes(ItemsList)$intersections
  dat_intersections <- as.data.frame(lapply(intersections, `length<-`, max(lengths(intersections))), stringsAsFactors = FALSE)
  writexl::write_xlsx(dat_intersections, file.path(out_dir, paste0(table_name, ".xlsx")))
  invisible(venn_plot)
}

for (regulation in regulations) {
  list_of_dat <- lapply(list_filenames, function(file) {
    readxl::read_excel(file) %>%
      dplyr::filter(Change == regulation)
  })
  dat_all <- dplyr::bind_rows(list_of_dat)

  # Stress-granule proteins only
  dat_SG <- dplyr::filter(dat_all, Gene %in% genes_keep)
  plot_venn(dat_SG, regulation, paste0("plot_venn_SG_", regulation),
            paste0("Intersections_SG_genes_", regulation), save_svg = TRUE)

  # All proteins
  plot_venn(dat_all, regulation, paste0("plot_venn_all_", regulation),
            paste0("intersections_all_genes_", regulation), save_svg = FALSE)
}
