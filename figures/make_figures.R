# Figures for the README, generated from the synthetic data only.
#
# Usage, from the repository folder:
#   Rscript figures/make_figures.R
#
# The data folder is fixed to synthetic_data/ (the setting in
# experiment_config.yaml and PHOSPHO_DATA_DIR are ignored), and the script stops
# if any input table is not marked Data_type = "synthetic". Pipeline outputs are
# written to synthetic_data/ (ignored by git); the figures to figures/.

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
config$data_dir <- file.path(root, "synthetic_data")
experiments <- c(HS = "Heat shock", H2O2 = "H₂O₂", Arsenite = "Arsenite", DEX = "Dexamethasone (DEX)")
out_dir <- file.path(root, "figures")
caption <- "Synthetic data: random values generated for demonstration; not experimental results."

# --- Guard: synthetic input only -------------------------------------------- #

for (e in names(experiments)) {
  for (f in c("lfq.peptides.csv", "lfq.proteins.csv", "lfq.protein-peptides.csv")) {
    d <- utils::read.csv(file.path(condition_dir(config, e), f), check.names = FALSE)
    if (!identical(names(d)[ncol(d)], "Data_type") || !all(d$Data_type == "synthetic")) {
      stop(file.path(condition_dir(config, e), f), " is not marked as synthetic data.")
    }
  }
}

# --- Pipeline runs ------------------------------------------------------------ #

results <- lapply(names(experiments), function(e) run_experiment(e, config))
names(results) <- names(experiments)
s <- config$settings
Sign_cutoff <- -10 * log10(s$pValue_cutoff)

colors_for <- function(e) {
  p <- config$experiments[[e]]
  c("downregulated" = p$col_control, "unchanged" = "#C2C2C2", "upregulated" = p$col_exp)
}

# --- Figure 1: volcano plots ---------------------------------------------------- #

volcanoes <- lapply(names(experiments), function(e) {
  plot_volcano(results[[e]]$dat_for_plot_cut, colors_for(e), Sign_cutoff, s$FC_cutoff,
               s$cutoff_present_FC, title = experiments[[e]], legend_title = FALSE) +
    ggplot2::theme(legend.position = "bottom") +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1, override.aes = list(size = 2, alpha = 1)))
})
fig_volcano <- patchwork::wrap_plots(volcanoes, ncol = 2) +
  patchwork::plot_annotation(
    title = "Phosphosite changes under stress (synthetic data)",
    subtitle = sprintf("Dashed lines: p = %s and %s-fold change; points beyond the axis limits are drawn at the edge",
                       s$pValue_cutoff, s$FC_cutoff),
    caption = caption
  )
ggplot2::ggsave(file.path(out_dir, "volcano_plots.png"), fig_volcano, width = 10, height = 8.5, dpi = 150)

# --- Figure 2: Venn diagrams of regulated phosphosites ------------------------ #

venn_panel <- function(regulation) {
  sets <- lapply(names(experiments), function(e) {
    d <- results[[e]]$dat_final
    unique(d$Gene_phosphosite[d$Change == regulation])
  })
  names(sets) <- unname(experiments)
  fill <- vapply(names(experiments), function(e) config$experiments[[e]]$col_exp, character(1))
  if (regulation == "downregulated") fill <- scales::muted(fill)
  ggvenn::ggvenn(sets, fill_color = unname(fill), stroke_size = 0.5, set_name_size = 4, text_size = 3.5) +
    ggplot2::ggtitle(paste(tools::toTitleCase(regulation), "phosphosites")) +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, size = 12),
                   panel.background = ggplot2::element_rect(fill = "white", colour = NA))
}
fig_venn <- patchwork::wrap_plots(venn_panel("upregulated"), venn_panel("downregulated"), nrow = 1) +
  patchwork::plot_annotation(title = "Regulated phosphosites shared between stress conditions (synthetic data)",
                             caption = caption)
ggplot2::ggsave(file.path(out_dir, "venn_phosphosites.png"), fig_venn, width = 12, height = 6, dpi = 150)

# --- Figure 3: phosphosite profile of one protein ----------------------------- #

profiles <- lapply(seq_along(experiments), function(i) {
  e <- names(experiments)[i]
  p <- plot_phosphoprofile(results[[e]]$dat_for_plot_cut, s$profile_gene,
                           config$experiments[[e]]$col_exp, s$profile_length) +
    ggplot2::ggtitle(experiments[[e]]) +
    ggplot2::ylab("Fold change [log2]") +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 11))
  if (i == length(experiments)) p <- p + ggplot2::theme(axis.title.x = ggplot2::element_text())
  p
})
fig_profile <- patchwork::wrap_plots(profiles, ncol = 1) +
  patchwork::plot_annotation(title = paste("Phosphosite profile of", s$profile_gene, "(synthetic data)"),
                             caption = caption)
set.seed(1)  # reproducible label placement by ggrepel
ggplot2::ggsave(file.path(out_dir, paste0("phosphoprofile_", s$profile_gene, ".png")), fig_profile,
                width = 9, height = 9, dpi = 150)

cat("Figures written to", out_dir, "\n")
