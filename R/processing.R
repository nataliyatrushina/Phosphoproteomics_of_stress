# Import and processing of PEAKS Online LFQ exports
#
# Required inputs per condition folder: lfq.peptides.csv, lfq.proteins.csv and
# lfq.protein-peptides.csv (for the start position of each peptide).

# Read phosphopeptides from lfq.peptides.csv.
# Sample columns are located by position (6-11: three control and three stress
# replicates; 13-14: group areas), as in the PEAKS Online export.
read_phosphopeptides <- function(cond_dir) {
  dat_orig <- utils::read.csv(file.path(cond_dir, "lfq.peptides.csv"), dec = ".")
  names(dat_orig)[6:11] <- c("control_1", "control_2", "control_3", "exp_1", "exp_2", "exp_3")
  names(dat_orig)[13:14] <- c("group_control", "group_exp")

  dat_orig %>%
    dplyr::select(Peptide, PTM, Significance, control_1, control_2, control_3,
                  exp_1, exp_2, exp_3, group_control, group_exp, Accession) %>%

    # Filter phosphorylated peptides
    dplyr::filter(grepl("Phosphorylation", PTM)) %>%

    dplyr::mutate(
      Phosphopeptide = Peptide,

      # Remove other modification tags
      Phosphopeptide = gsub("\\(\\+57\\.02\\)", "", Phosphopeptide),
      Phosphopeptide = gsub("\\(\\+15\\.99\\)", "", Phosphopeptide),
      Phosphopeptide = gsub("\\(\\+42\\.01\\)", "", Phosphopeptide),

      FC = group_exp / group_control,
      logFC = log2(FC),
      Significance = as.numeric(Significance),
      pvalue = 10^(-Significance / 10),

      # Remove all bracketed modification tags
      Peptide_sequence = qdap::bracketX(Peptide, fix.space = FALSE)
    ) %>%
    dplyr::mutate(Accession = strsplit(as.character(Accession), ":")) %>%
    tidyr::unnest(Accession) %>%
    dplyr::mutate(Uniprot_accession = sub("\\|.*", "", Accession))
}

# Add descriptions and gene names from lfq.proteins.csv.
# Underscores in gene names are replaced with "-" because "_" separates gene
# and phosphosite in the labels.
add_protein_descriptions <- function(dat, cond_dir) {
  prot <- utils::read.csv(file.path(cond_dir, "lfq.proteins.csv"), dec = ".") %>%
    dplyr::select(Accession, Description)

  dat %>%
    dplyr::left_join(prot, by = "Accession") %>%
    dplyr::mutate(
      Gene = sub(" .*", "", sub(".*GN=", "", Description)),
      Gene = gsub("_", "-", Gene),
      Full_description = Description,
      Description = sub("OS.*", "", Description)  # remove the text from "OS" onwards
    )
}

# Apply the gene-name convention of add_protein_descriptions() to a gene list
normalise_gene_names <- function(genes) gsub("_", "-", genes)

# Start position of each phosphopeptide from lfq.protein-peptides.csv
read_start_table <- function(cond_dir) {
  readr::read_csv(file.path(cond_dir, "lfq.protein-peptides.csv"), show_col_types = FALSE) %>%
    dplyr::filter(grepl("Phosphorylation", PTM)) %>%
    dplyr::select(Peptide, Start) %>%
    dplyr::mutate(Peptide = sub("\\.[A-Z]", "", sub("[A-Z]\\.", "", Peptide))) %>%
    # Deduplicate: some peptides appear twice with different flanking residues
    dplyr::distinct(Peptide, .keep_all = TRUE)
}

# Prioritise SwissProt entries, add start positions and annotate phosphosites
annotate_phosphosites <- function(dat_proc, reviewed, start_table) {
  dat_proc_out <- dat_proc %>%
    dplyr::mutate(
      Database = ifelse(Uniprot_accession %in% reviewed$SwissProt, "SwissProt", "TrEMBL"),
      Database = factor(Database, levels = c("SwissProt", "TrEMBL"))
    ) %>%
    dplyr::arrange(Database) %>%
    dplyr::left_join(start_table, by = "Peptide") %>%
    # Remove peptides whose start could not be identified
    dplyr::filter(!is.na(Start))

  dat_proc_out$Phosphopeptide_matrix <- as.matrix(dat_proc_out[, "Phosphopeptide"])
  dat_proc_out$Phosphomarks <- apply(dat_proc_out$Phosphopeptide_matrix, 1, get_list_phosphomarks)

  dat_proc_out$Phosphosite_positions <- mapply(get_list_phosphosites, dat_proc_out$Phosphopeptide, dat_proc_out$Start)

  dat_proc_out$Phosphoresidues <- mapply(get_list_residues, dat_proc_out$Peptide_sequence, dat_proc_out$Phosphomarks)
  dat_proc_out$Phosphoresidues <- strsplit(dat_proc_out$Phosphoresidues, "")
  dat_proc_out$Phosphoresidues <- vapply(dat_proc_out$Phosphoresidues, paste, collapse = ", ", character(1L))

  dat_proc_out$Phosphosite <- mapply(paste_phosphosites, dat_proc_out$Phosphoresidues, dat_proc_out$Phosphosite_positions)
  dat_proc_out$Phosphosite <- sapply(dat_proc_out$Phosphosite, unlist)
  dat_proc_out$Phosphosite <- vapply(dat_proc_out$Phosphosite, paste, collapse = ", ", character(1L))

  dat_proc_out %>%
    dplyr::mutate(
      PhosPep = Phosphopeptide,
      PhosPep = gsub("S\\(\\+79.97\\)", "pS", PhosPep),
      PhosPep = gsub("T\\(\\+79.97\\)", "pT", PhosPep),
      PhosPep = gsub("Y\\(\\+79.97\\)", "pY", PhosPep)
    )
}

# Classify detection (all samples / unique in control / unique in experiment).
# Peptides with one or two missing values in a group are excluded by design.
# norm_opt = "norm": for peptides detected in all samples, control intensities
# are divided by the control protein area and stress intensities by the stress
# protein area (columns 16 and 17 of `proteome_file`); the normalised values
# are re-tested with Welch's t-test.
summarise_detection <- function(dat_proc_out, norm_opt, proteome_file = NULL) {
  if (norm_opt == "norm") {

    norm_prot <- utils::read.csv(proteome_file, dec = ".")
    # Normalisation by the mean area of each group
    group_control_A <- colnames(norm_prot[16])  # "*.Area"
    group_exp_A <- colnames(norm_prot[17])      # "*.Area"
    colnames(norm_prot)[which(names(norm_prot) == group_control_A)] <- "prot_control"
    colnames(norm_prot)[which(names(norm_prot) == group_exp_A)] <- "prot_exp"
    norm_prot <- norm_prot[c("Accession", "prot_control", "prot_exp")]

    norm_prot$Uniprot_accession <- sub("\\|.*", "", norm_prot$Accession)
    dat_proc_out_norm <- merge(x = dat_proc_out, y = norm_prot, by = c("Accession", "Uniprot_accession"), all.x = TRUE, sort = TRUE)
    dat_proc_out_norm <- dat_proc_out_norm[!is.na(dat_proc_out_norm$prot_control), ]

    message("NORMALIZING")
    dat_fin <- dat_proc_out_norm
    unique_control <- dplyr::filter(dat_fin, (control_1 != 0 & control_2 != 0 & control_3 != 0) & (exp_1 == 0 & exp_2 == 0 & exp_3 == 0))
    if (nrow(unique_control) > 0) unique_control$Detected <- "Unique in control"
    unique_exp <- dplyr::filter(dat_fin, (control_1 == 0 & control_2 == 0 & control_3 == 0) & (exp_1 != 0 & exp_2 != 0 & exp_3 != 0))
    if (nrow(unique_exp) > 0) unique_exp$Detected <- "Unique in experiment"
    detected_in_all <- dplyr::filter(dat_fin, control_1 != 0 & control_2 != 0 & control_3 != 0 & exp_1 != 0 & exp_2 != 0 & exp_3 != 0)
    detected_in_all$Detected <- "In all samples"

    # Each group is divided by the protein abundance of the same group, so that
    # fold changes reflect phosphorylation relative to protein abundance.
    detected_in_all <- detected_in_all %>%
      dplyr::mutate(
        norm_control_1 = control_1 / prot_control,
        norm_control_2 = control_2 / prot_control,
        norm_control_3 = control_3 / prot_control,
        norm_exp_1 = exp_1 / prot_exp,
        norm_exp_2 = exp_2 / prot_exp,
        norm_exp_3 = exp_3 / prot_exp,
        norm_group_control = (norm_control_1 + norm_control_2 + norm_control_3) / 3,
        norm_group_exp = (norm_exp_1 + norm_exp_2 + norm_exp_3) / 3,
        FC = norm_group_exp / norm_group_control,
        logFC = log2(FC)
      )

    sum_control <- data.matrix(dplyr::select(detected_in_all, norm_control_1, norm_control_2, norm_control_3))
    sum_exp <- data.matrix(dplyr::select(detected_in_all, norm_exp_1, norm_exp_2, norm_exp_3))
    sum_control_log <- log2(sum_control)
    sum_exp_log <- log2(sum_exp)

    # Welch's t-test for every peptide (no variance pre-test)
    stat_phosph <- matrixTests::row_t_welch(sum_control_log, sum_exp_log, alternative = "two.sided", conf.level = 0.95)

    detected_in_all$new_pvalue <- stat_phosph$pvalue
    detected_in_all$adjusted_new_pvalue <- matrix(stats::p.adjust(as.vector(as.matrix(detected_in_all$new_pvalue)), method = 'fdr'))
    detected_in_all$Significance_new <- -10 * log10(detected_in_all$new_pvalue)
    detected_in_all$Significance_new_adjusted <- -10 * log10(detected_in_all$adjusted_new_pvalue)
    dat_fin_3or3 <- plyr::rbind.fill(unique_control, detected_in_all, unique_exp)
    dat_final <- dat_fin_3or3[c("Accession", "PhosPep", "Phosphopeptide", "Gene", "Description", "Phosphosite", "FC", "logFC", "Significance_new", "Detected")]

  } else {

    message("NOT NORMALIZING")
    dat_fin <- dat_proc_out
    unique_control <- dat_fin %>% dplyr::filter((control_1 != 0 & control_2 != 0 & control_3 != 0) & (exp_1 == 0 & exp_2 == 0 & exp_3 == 0))
    unique_control$Detected <- "Unique in control"
    unique_exp <- dplyr::filter(dat_fin, (control_1 == 0 & control_2 == 0 & control_3 == 0) & (exp_1 != 0 & exp_2 != 0 & exp_3 != 0))
    unique_exp$Detected <- "Unique in experiment"
    detected_in_all <- dplyr::filter(dat_fin, control_1 != 0 & control_2 != 0 & control_3 != 0 & exp_1 != 0 & exp_2 != 0 & exp_3 != 0)
    detected_in_all$Detected <- "In all samples"

    dat_fin_3or3 <- plyr::rbind.fill(unique_control, detected_in_all, unique_exp)
    dat_final <- dat_fin_3or3[c("Accession", "PhosPep", "Phosphopeptide", "Gene", "Description", "Phosphosite", "FC", "logFC", "Significance", "Detected")]
  }
  dat_final
}

# Assign up-/down-regulated/unchanged and split multiply phosphorylated peptides
# into one row per phosphosite.
classify_changes <- function(dat_final, Sign_cutoff, FC_cutoff, experiment_choice) {
  dat_final %>%
    dplyr::mutate(
      Significance_new = if ("Significance_new" %in% names(.)) Significance_new else Significance
    ) %>%
    dplyr::mutate(
      Change = dplyr::case_when(
        Significance_new <= Sign_cutoff ~ "unchanged",
        FC >= FC_cutoff | Detected == "Unique in experiment" ~ "upregulated",
        FC <= 1 / FC_cutoff | Detected == "Unique in control" ~ "downregulated",
        TRUE ~ "unchanged"
      ),
      Condition = experiment_choice
    ) %>%
    dplyr::mutate(Phosphosite = strsplit(as.character(Phosphosite), ", ")) %>%
    tidyr::unnest(Phosphosite) %>%
    tidyr::unite("Gene_phosphosite", c("Gene", "Phosphosite"), remove = FALSE)
}

# Values beyond the display cut-offs are set to +/-Inf (drawn at the plot edge)
cut_for_plot <- function(dat_final, cutoff_present_sign, cutoff_present_FC) {
  dat_final %>%
    dplyr::mutate(
      Significance_new = dplyr::case_when(
        Significance_new >= cutoff_present_sign ~ Inf,
        TRUE ~ Significance_new
      ),
      logFC = dplyr::case_when(
        logFC >= cutoff_present_FC ~ Inf,
        logFC <= -cutoff_present_FC ~ -Inf,
        TRUE ~ logFC
      )
    )
}
