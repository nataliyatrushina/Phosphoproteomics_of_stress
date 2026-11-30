# Run the complete analysis for one experiment (one stress condition vs control)

run_experiment <- function(experiment_choice, config) {
  params <- config$experiments[[experiment_choice]]
  s <- config$settings
  cond_dir <- condition_dir(config, experiment_choice)
  if (!has_data(config, experiment_choice)) {
    stop("No data for ", experiment_choice, ": ", file.path(cond_dir, "lfq.peptides.csv"),
         " does not exist.", call. = FALSE)
  }

  Sign_cutoff <- -10 * log10(s$pValue_cutoff)
  colors <- c("downregulated" = params$col_control, "unchanged" = "#C2C2C2", "upregulated" = params$col_exp)
  output_dir <- output_dir_for(config, experiment_choice)
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  out <- function(name) file.path(output_dir, paste0(params$norm_opt, "_", name))

  # --- Dataset processing --------------------------------------------------- #
  # Priority is given to reviewed entries from SwissProt
  reviewed <- utils::read.csv(file.path(config$data_dir, "Rat_SP_for_priority.txt"))

  dat_proc_out <- read_phosphopeptides(cond_dir) %>%
    add_protein_descriptions(cond_dir) %>%
    annotate_phosphosites(reviewed, read_start_table(cond_dir))

  dat_final <- dat_proc_out %>%
    summarise_detection(params$norm_opt,
                        file.path(config$data_dir, params$dir_proteomics, "lfq.proteins.csv")) %>%
    classify_changes(Sign_cutoff, s$FC_cutoff, experiment_choice)

  writexl::write_xlsx(dat_final, file.path(output_dir, "Dataset_processesed_annotated_for_iGPS_and_KEA2_full.xlsx"))

  # --- Volcano plots -------------------------------------------------------- #
  volcano_args <- list(colors = colors, Sign_cutoff = Sign_cutoff, FC_cutoff = s$FC_cutoff,
                       cutoff_present_FC = s$cutoff_present_FC, title = experiment_choice)

  # Full data, without values set to Inf
  p <- do.call(plot_volcano, c(list(data = dat_final), volcano_args))
  save_plot(p, out("volcano_plot"), width = 6, height = 4, rds = TRUE)

  dat_for_plot_cut <- cut_for_plot(dat_final, s$cutoff_present_sign, s$cutoff_present_FC)
  p <- do.call(plot_volcano, c(list(data = dat_for_plot_cut), volcano_args))
  save_plot(p, out("volcano_plot_cut"), width = 6, height = 4, rds = TRUE)

  # Stress-granule proteins highlighted
  genes_sg <- normalise_gene_names(readr::read_lines(file.path(config$data_dir, "knownSG_rat_orthologs.txt")))
  p <- do.call(plot_volcano_highlight,
               c(list(dat_for_plot_cut = dat_for_plot_cut, genes_selected = genes_sg,
                      label = "Stress granule\nassociated proteins"), volcano_args))
  save_plot(p, out("volcano_plot_cut_selected"), width = 6, height = 4, rds = TRUE)

  # One protein highlighted (G3bp1 by default)
  p <- do.call(plot_volcano_highlight,
               c(list(dat_for_plot_cut = dat_for_plot_cut, genes_selected = s$profile_gene,
                      label = s$profile_gene), volcano_args))
  save_plot(p, out(paste0("volcano_plot_cut_", s$profile_gene)), width = 6, height = 4, rds = TRUE)

  # --- Microtubule system ------------------------------------------------------ #
  mt <- select_mt_groups(dat_for_plot_cut)
  if (interactive()) print_mt_summary(mt)
  p_MT_groups <- plot_mt_groups(dat_for_plot_cut, mt, colors, Sign_cutoff, s$FC_cutoff, s$cutoff_present_FC)
  save_plot(p_MT_groups, out("volcano_plot_MTsystem"), width = 7, height = 6)

  # --- Single protein: phosphosite profile and heatmap ------------------------- #
  plot_phosphosites <- plot_phosphoprofile(dat_for_plot_cut, s$profile_gene, params$col_exp, s$profile_length)
  if (is.null(plot_phosphosites)) {
    message("No phosphosites of ", s$profile_gene, " in ", experiment_choice, "; profile skipped.")
  } else {
    save_plot(plot_phosphosites, out("phosphoprofile"), width = 8, height = 2, rds = TRUE)
  }

  plot_pheatmap_standard <- plot_sample_heatmap(dat_proc_out, s$profile_gene)
  if (!is.null(plot_pheatmap_standard)) {
    ggplot2::ggsave(filename = paste0(out("pheatmap_standard"), ".svg"),
                    plot = plot_pheatmap_standard, width = 7, height = 6)
  }

  invisible(list(
    experiment = experiment_choice,
    output_dir = output_dir,
    dat_proc_out = dat_proc_out,
    dat_final = dat_final,
    dat_for_plot_cut = dat_for_plot_cut,
    dat_MT = mt_category_table(dat_for_plot_cut),
    plots = list(volcano_plot_MTsystem = p_MT_groups,
                 phosphoprofile = plot_phosphosites,
                 pheatmap_standard = plot_pheatmap_standard)
  ))
}
