# Plots: volcano plots, microtubule-system volcano plot, phosphosite profile, heatmap

# Basic volcano plot (-10lgP against log2 fold change)
plot_volcano <- function(data, colors, Sign_cutoff, FC_cutoff, cutoff_present_FC,
                         title, legend_title = TRUE) {
  theme_args <- list(
    plot.title = ggplot2::element_text(color = "black", size = 10),
    axis.text.x = ggplot2::element_text(color = "black"),
    axis.text.y = ggplot2::element_text(color = "black"),
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = "top"
  )
  if (!legend_title) theme_args$legend.title <- ggplot2::element_blank()

  ggplot2::ggplot(data, ggplot2::aes(x = logFC, y = Significance_new, colour = Change,
                                     text = paste("Gene:", Gene, "\n", "Description:", Description))) +
    ggplot2::geom_point(size = 0.7, alpha = 0.4) +
    ggplot2::scale_colour_manual(values = colors, breaks = c("downregulated", "unchanged", "upregulated")) +
    ggplot2::geom_hline(yintercept = Sign_cutoff, colour = "gray", linetype = "dashed") +
    ggplot2::geom_vline(xintercept = log2(FC_cutoff), colour = "gray", linetype = "dashed") +
    ggplot2::geom_vline(xintercept = -log2(FC_cutoff), colour = "gray", linetype = "dashed") +
    ggplot2::scale_x_continuous(name = "Fold Change [log2]", breaks = seq(-10, 10, 1),
                                limits = if (is.finite(cutoff_present_FC)) c(-cutoff_present_FC, cutoff_present_FC) else NULL) +
    ggplot2::scale_y_continuous(name = "P Value [-10lg]", breaks = seq(0, 1000, 10)) +
    ggplot2::ggtitle(title) +
    ggplot2::theme_bw(base_size = 10) +
    do.call(ggplot2::theme, theme_args)
}

# Volcano plot with a set of genes highlighted as red circles
plot_volcano_highlight <- function(dat_for_plot_cut, genes_selected, label, colors,
                                   Sign_cutoff, FC_cutoff, cutoff_present_FC, title) {
  dat_selected <- dat_for_plot_cut %>%
    dplyr::filter(Gene %in% genes_selected) %>%
    dplyr::group_by(logFC, Significance_new) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup()

  plot_volcano(dplyr::filter(dat_for_plot_cut, !Gene %in% genes_selected), colors,
               Sign_cutoff, FC_cutoff, cutoff_present_FC, title, legend_title = FALSE) +
    ggplot2::geom_point(
      data = dat_selected,
      ggplot2::aes(shape = !!label),
      fill = "red",
      color = "white",
      size = 1.5,
      alpha = 0.5
    ) +
    ggplot2::scale_shape_manual(
      name = "",
      values = stats::setNames(21, label),
      breaks = label,
      guide = ggplot2::guide_legend(nrow = 1)
    )
}

# --- Microtubule (MT) system ------------------------------------------------- #

mt_groups <- function() {
  list(
    MT_struct = list(label = "Structure proteins", color = "#FFBD00", field = "Gene",
                     patterns = c("Tubb", "Tuba")),
    nucl = list(label = "Nucleators", color = "#008F1D", field = "Gene",
                patterns = c("Tubg")),
    MAP = list(label = "MT-binding proteins", color = "#390099", field = "Gene",
               patterns = c("Map1a", "Map1b", "Map1s", "Map2\\b", "Mapt", "Map4\\b", "Map6", "Map7")),
    EB = list(label = "End-binding proteins", color = "#FF5400", field = "Gene",
              patterns = c("Mapre", "Clasp")),
    # Synonyms: Stmn2 (Scg10), Stmn3 (Sclip), Stmn4 (Rb3)
    stmn = list(label = "Tubulin-sequestering\nproteins", color = "#ff0000", field = "Gene",
                patterns = c("Stmn", "rb3")),
    sever = list(label = "MT-severing proteins", color = "#FF0054", field = "Description",
                 patterns = c("katanin", "fidgetin", "spastin")),
    transp = list(label = "MT-transport proteins", color = "#9E0059", field = "Description",
                  patterns = c("kinesin", "dynein"))
  )
}

# Rows of `data` that belong to each MT group (a protein can match several groups)
select_mt_groups <- function(data) {
  lapply(mt_groups(), function(g) {
    dplyr::filter(data, grepl(paste(g$patterns, collapse = "|"), ignore.case = TRUE, .data[[g$field]]))
  })
}

# Table of MT-system phosphosites with their category (first matching group)
mt_category_table <- function(data) {
  g <- mt_groups()
  pat <- function(name) paste(g[[name]]$patterns, collapse = "|")
  data %>%
    dplyr::mutate(Category = dplyr::case_when(
      grepl(pat("MT_struct"), Gene, ignore.case = TRUE) ~ "Structure proteins",
      grepl(pat("nucl"), Gene, ignore.case = TRUE) ~ "Nucleators",
      grepl(pat("MAP"), Gene, ignore.case = TRUE) ~ "MT-binding proteins",
      grepl(pat("EB"), Gene, ignore.case = TRUE) ~ "End-binding proteins",
      grepl(pat("stmn"), Gene, ignore.case = TRUE) ~ "Tubulin-sequestering\nproteins",
      grepl(pat("sever"), Description, ignore.case = TRUE) ~ "MT-severing proteins",
      grepl(pat("transp"), Description, ignore.case = TRUE) ~ "MT-transport proteins",
      TRUE ~ NA_character_
    )) %>%
    dplyr::filter(!grepl("at$", Gene, ignore.case = TRUE) & !grepl("at$", Description, ignore.case = TRUE)) %>%
    dplyr::filter(!is.na(Category)) %>%
    dplyr::select(Category, Gene_phosphosite, logFC, Significance_new, Change) %>%
    dplyr::arrange(Gene_phosphosite, Category) %>%
    dplyr::rename(
      "Gene Phosphosite" = Gene_phosphosite,
      "Fold Change [log₂]" = logFC,
      "P Value [-10lg]" = Significance_new,
      "Change direction" = Change
    )
}

# Print the MT-system proteins found and the changed phosphosites
print_mt_summary <- function(mt) {
  print("1) All found in dataset, 2) DEPs")
  for (name in names(mt)) {
    print(mt_groups()[[name]]$label)
    print(mt[[name]]$Gene)
    print(mt[[name]]$Gene_phosphosite[mt[[name]]$Change != "unchanged"])
  }
}

# Volcano plot with MT-system groups highlighted (transport proteins are not drawn)
plot_mt_groups <- function(dat_for_plot_cut, mt, colors, Sign_cutoff, FC_cutoff, cutoff_present_FC) {
  g <- mt_groups()
  df_nonMT <- dat_for_plot_cut
  for (name in names(mt)) df_nonMT <- df_nonMT[!df_nonMT$Gene %in% mt[[name]]$Gene, ]

  labs <- function(name) mt[[name]]$Gene_phosphosite[mt[[name]]$Change != "unchanged"]
  changed <- function(name) mt[[name]][mt[[name]]$Change != "unchanged", ]
  col <- function(name) g[[name]]$color

  ggplot2::ggplot(df_nonMT, ggplot2::aes(x = logFC, y = Significance_new, colour = Change,
                                         text = paste("Gene:", Gene, "\n", "Description:", Description))) +
    ggplot2::geom_point(size = 0.7, alpha = 0.4) +
    ggplot2::scale_colour_manual(values = colors) +
    ggplot2::geom_hline(yintercept = Sign_cutoff, colour = "gray", linetype = "dashed") +
    ggplot2::geom_vline(xintercept = log2(FC_cutoff), colour = "gray", linetype = "dashed") +
    ggplot2::geom_vline(xintercept = -log2(FC_cutoff), colour = "gray", linetype = "dashed") +
    ggplot2::geom_point(data = mt$MT_struct, ggplot2::aes(fill = !!col("MT_struct")), size = 1.5, shape = 21, alpha = 0.8) +
    ggrepel::geom_text_repel(data = changed("MT_struct"), direction = "y",
                             ggplot2::aes(label = !!labs("MT_struct")), color = col("MT_struct"),
                             size = 2, max.overlaps = Inf) +
    ggplot2::geom_point(data = mt$nucl, ggplot2::aes(fill = !!col("nucl")), color = "white", size = 1.5, shape = 21, alpha = 0.8) +
    ggrepel::geom_text_repel(data = changed("nucl"),
                             ggplot2::aes(label = !!labs("nucl")), color = col("nucl"),
                             size = 2, max.overlaps = Inf) +
    ggplot2::geom_point(data = mt$MAP, ggplot2::aes(fill = !!col("MAP")), color = "white", size = 1.5, shape = 21, alpha = 0.8) +
    ggrepel::geom_text_repel(data = changed("MAP"),
                             ggplot2::aes(label = !!labs("MAP")), color = col("MAP"),
                             size = 2, max.overlaps = Inf) +
    ggplot2::geom_point(data = mt$EB, ggplot2::aes(fill = !!col("EB")), color = "white", size = 1.5, shape = 21, alpha = 0.8) +
    ggrepel::geom_text_repel(data = changed("EB"),
                             ggplot2::aes(label = !!labs("EB")), color = col("EB"),
                             size = 2, max.overlaps = Inf) +
    ggplot2::geom_point(data = mt$stmn, ggplot2::aes(fill = !!col("stmn")), color = "white", size = 1.5, shape = 21, alpha = 0.8) +
    ggrepel::geom_text_repel(data = changed("stmn"), direction = "x",
                             ggplot2::aes(label = !!labs("stmn")), color = col("stmn"),
                             size = 2, max.overlaps = Inf) +
    ggplot2::geom_point(data = mt$sever, ggplot2::aes(fill = !!col("sever")), color = "white", size = 1.5, shape = 21, alpha = 0.8) +
    ggrepel::geom_text_repel(data = changed("sever"), direction = "x",
                             ggplot2::aes(label = !!labs("sever")), color = col("sever"),
                             size = 2, max.overlaps = Inf) +
    ggplot2::scale_fill_identity(name = "MT skeleton components",
                                 breaks = unname(vapply(g[c("MT_struct", "nucl", "MAP", "EB", "stmn", "sever")], `[[`, character(1), "color")),
                                 labels = c("Structure proteins", "Nucleators", "MT-binding proteins",
                                            "End-binding proteins", "Tubulin-sequestering\nproteins",
                                            "MT-severing proteins"),
                                 guide = ggplot2::guide_legend(nrow = 3)) +
    ggplot2::scale_x_continuous(name = "Fold Change [log2]", breaks = seq(-10, 10, 1),
                                limits = if (is.finite(cutoff_present_FC)) c(-cutoff_present_FC, cutoff_present_FC) else NULL) +
    ggplot2::scale_y_continuous(name = "P Value [-10lg]", breaks = seq(0, 1000, 10)) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(color = "black", size = 10),
      axis.text.x = ggplot2::element_text(color = "black"),
      axis.text.y = ggplot2::element_text(color = "black"),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "top"
    ) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 3))
}

# --- Single protein ------------------------------------------------------------ #

# Phosphosite profile: log2 fold change of each phosphosite along the protein.
# The x-axis runs to `protein_length`, or to the last phosphosite rounded up to
# 50 residues when the length is not given.
plot_phosphoprofile <- function(dat_for_plot_cut, gene, col_exp, protein_length = NULL) {
  dat_selected_protein <- dat_for_plot_cut[dat_for_plot_cut$Gene == gene, ]
  if (nrow(dat_selected_protein) == 0) return(NULL)

  dat_selected_protein$Phosphoposition <- gsub('\\D+', '', dat_selected_protein$Phosphosite)
  dat_selected_protein$Phosphoposition <- as.numeric(dat_selected_protein$Phosphoposition)
  dat_selected_protein$Plotting <- 1
  dat_selected_protein <- dat_selected_protein %>%
    dplyr::mutate(.labs_sele = dplyr::if_else(duplicated(Phosphosite), NA_character_, Phosphosite))

  x_max <- if (is.null(protein_length)) {
    50 * ceiling(max(dat_selected_protein$Phosphoposition, na.rm = TRUE) / 50)
  } else {
    protein_length
  }
  y_max <- ceiling(max(abs(dat_selected_protein$logFC), na.rm = TRUE))

  ggplot2::ggplot(dat_selected_protein, ggplot2::aes(x = Phosphoposition, y = logFC)) +
    ggplot2::geom_point(stat = "identity", color = col_exp, size = 1) +
    ggplot2::geom_hline(yintercept = 0, color = "black") +
    ggplot2::ggtitle(paste("Phosphoprofile of", gene)) +
    ggplot2::xlab("Residue number") +
    ggplot2::scale_x_continuous(limits = c(0, x_max), breaks = seq(0, 2800, 50)) +
    ggplot2::scale_y_continuous(limits = c(-y_max, y_max)) +
    ggrepel::geom_text_repel(data = dat_selected_protein,
                             ggplot2::aes(label = .labs_sele),
                             color = col_exp,
                             size = 3.5, max.overlaps = Inf) +
    ggplot2::geom_linerange(ggplot2::aes(x = Phosphoposition, ymax = logFC, ymin = 0),
                            linewidth = 0.2) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      plot.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(color = "black", size = 11),
      legend.title = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank()
    )
}

# Heatmap of z-scored sample intensities for all phosphopeptides of one gene
plot_sample_heatmap <- function(dat_proc_out, gene) {
  dat_selected_protein <- dat_proc_out[grepl(gene, dat_proc_out$Gene), ]
  if (nrow(dat_selected_protein) < 2) return(NULL)
  dat_selected_protein <- tidyr::unite(dat_selected_protein, "peptide_phosphosite",
                                       c("Peptide", "Gene", "Phosphosite"), remove = FALSE)

  dat_for_heatmap <- dat_selected_protein[c("peptide_phosphosite", "control_1", "control_2", "control_3", "exp_1", "exp_2", "exp_3")] %>%
    as.data.frame()
  rownames(dat_for_heatmap) <- dat_for_heatmap$peptide_phosphosite
  dat_for_heatmap <- dat_for_heatmap[c("control_1", "control_2", "control_3", "exp_1", "exp_2", "exp_3")]
  data_matrix <- as.matrix(dat_for_heatmap)

  cal_z_score <- function(x) (x - mean(x)) / stats::sd(x)
  data_norm <- t(apply(data_matrix, 1, cal_z_score))
  data_norm <- stats::na.omit(data_norm)
  pheatmap::pheatmap(data_norm, cluster_cols = FALSE, silent = !interactive())  # columns in sample order
}
