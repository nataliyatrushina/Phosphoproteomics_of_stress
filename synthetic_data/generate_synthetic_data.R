# ============================================================================ #
# generate_synthetic_data.R
#
# *** SYNTHETIC DATA ***
#
# Generates an artificial example dataset in the layout of a PEAKS Online
# label-free quantification (LFQ) export, so that the pipeline can be run and
# tested without the unpublished experimental data.
#
# Nothing in the generated files was measured. Peptide sequences, intensities
# (areas), significance values and phosphosite positions are random. Only the
# protein accessions, UniProt entry names, gene symbols, protein names and
# masses are real; they were taken from UniProtKB and are listed in
# reference/proteins_used.tsv.
#
# Usage, from the repository root:
#   Rscript synthetic_data/generate_synthetic_data.R
# Optional first argument: the output folder (default "synthetic_data").
#
# Requirements: R >= 3.6 (for the current sample() algorithm), base R only.
# The output is deterministic because the random seed is fixed.
# ============================================================================ #

args <- commandArgs(trailingOnly = TRUE)
out_root <- if (length(args) >= 1) args[[1]] else "synthetic_data"
ref_file <- file.path(out_root, "reference", "proteins_used.tsv")
if (!file.exists(ref_file)) {
  stop("Cannot find ", ref_file, ". Run this script from the repository root.")
}

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261130)

# ---------------------------------------------------------------------------- #
# --- Conditions ------------------------------------------------------------- #
# ---------------------------------------------------------------------------- #

# Folder names match `condition` in experiment_config.yaml. Sample and group
# names follow the PEAKS Online export headers supplied by the author for
# arsenite and DEX. The HS and H2O2 names follow the same pattern (assumption);
# the pipeline locates these columns by position. DEX is generated last, so
# that adding it did not change the random values of the other conditions.
conditions <- list(
  HS = c(folder = "HS_phosph",
         ctrl_sample = "control_hs_enriched", exp_sample = "hs_enriched",
         ctrl_group = "control_HS", exp_group = "HS"),
  H2O2 = c(folder = "H2O2_phosph",
           ctrl_sample = "control_h2o2_enriched", exp_sample = "h2o2_enriched",
           ctrl_group = "control_H2O2", exp_group = "H2O2"),
  Arsenite = c(folder = "Arsenite_phosph",
               ctrl_sample = "control_ar_enriched", exp_sample = "arsenite_enriched",
               ctrl_group = "control_arsenite", exp_group = "arsenite"),
  DEX = c(folder = "DEX_phosph",
          ctrl_sample = "control_dex_enriched", exp_sample = "dex_enriched",
          ctrl_group = "control_DEX", exp_group = "DEX")
)

# The author's stress-granule gene list (copied unchanged into synthetic_data/).
# It is only read here, to check that the synthetic data contain such genes.
sg_file <- file.path(out_root, "knownSG_rat_orthologs.txt")
if (!file.exists(sg_file)) stop("Cannot find ", sg_file, ".")
sg_genes <- trimws(readLines(sg_file, warn = FALSE))

# ---------------------------------------------------------------------------- #
# --- Proteins (real UniProtKB entries) -------------------------------------- #
# ---------------------------------------------------------------------------- #

prot <- utils::read.delim(ref_file, check.names = FALSE, stringsAsFactors = FALSE,
                          quote = "")
names(prot) <- c("accession", "entry_name", "gene", "protein_names", "length",
                 "mass", "reviewed", "organism_id", "in_sp_file")
prot <- prot[order(prot$gene), ]
rownames(prot) <- NULL

stopifnot("G3bp1" %in% sg_genes, sum(prot$gene %in% sg_genes) >= 10,
          !anyDuplicated(prot$gene))

prot$short_name <- sub(" \\[.*$", "", sub(" \\(.*$", "", prot$protein_names))
# The pipeline truncates descriptions at the first "OS"; verify that no protein name contains it.
stopifnot(!any(grepl("OS", prot$short_name)))

prot$peaks_acc <- paste0(prot$accession, "|", prot$entry_name)
prot$description <- paste0(prot$short_name,
                           " OS=Rattus norvegicus OX=10116 GN=", prot$gene)

# Every generated table gets a last column Data_type = "synthetic". The
# pipeline reads columns by name or by fixed position (6-17), so a column added
# at the end does not change what it reads.
add_data_type <- function(df) {
  df$Data_type <- "synthetic"
  df
}

# ---------------------------------------------------------------------------- #
# --- Peptide construction --------------------------------------------------- #
# ---------------------------------------------------------------------------- #

# Residues for the peptide body. C, M and K are added only as modified
# residues; K and R otherwise appear only at the C-terminus (tryptic peptides).
body_aa <- c("A", "D", "E", "F", "G", "H", "I", "L", "N", "P", "Q", "S", "T", "V", "W", "Y")
body_w  <- c(8, 5, 7, 4, 7, 2, 5, 9, 4, 5, 4, 9, 6, 7, 1, 3)

tag_phos <- "(+79.97)"
tag_cam  <- "(+57.02)"
tag_ox   <- "(+15.99)"
tag_ac   <- "(+42.01)"

# Monoisotopic residue and modification masses (Da)
aa_mass <- c(A = 71.03711, R = 156.10111, N = 114.04293, D = 115.02694,
             C = 103.00919, E = 129.04259, Q = 128.05858, G = 57.02146,
             H = 137.05891, I = 113.08406, L = 113.08406, K = 128.09496,
             M = 131.04049, F = 147.06841, P = 97.05276, S = 87.03203,
             T = 101.04768, W = 186.07931, Y = 163.06333, V = 99.06841)
mod_mass <- c("(+79.97)" = 79.96633, "(+57.02)" = 57.02146,
              "(+15.99)" = 15.99491, "(+42.01)" = 42.01057)

pick_one <- function(x) x[sample.int(length(x), 1)]

make_peptide <- function(n_phos) {
  len <- sample(7:20, 1)
  n_body <- len - 1
  body <- sample(body_aa, n_body, replace = TRUE, prob = body_w)
  tags <- character(n_body)
  free <- seq_len(n_body)
  ptm <- character(0)

  if (n_phos > 0) {
    sites <- free[sample.int(length(free), n_phos)]
    body[sites] <- sample(c("S", "T", "Y"), n_phos, replace = TRUE,
                          prob = c(0.80, 0.17, 0.03))
    tags[sites] <- tag_phos
    free <- setdiff(free, sites)
  }

  # The pipeline handles at most five modifications per peptide.
  n_other <- 5 - n_phos
  add_mod <- function(p, residue, tag, name) {
    if (runif(1) < p && n_other > 0 && length(free) > 0) {
      i <- pick_one(free)
      body[i] <<- residue
      tags[i] <<- tag
      free <<- setdiff(free, i)
      n_other <<- n_other - 1
      ptm <<- c(ptm, name)
    }
  }
  add_mod(0.25, "C", tag_cam, "Carbamidomethylation")
  add_mod(0.15, "M", tag_ox,  "Oxidation (M)")
  add_mod(0.04, "K", tag_ac,  "Acetylation (K)")
  if (n_phos > 0) ptm <- c(ptm, "Phosphorylation (STY)")

  list(residues = c(body, pick_one(c("K", "R"))),
       tags = c(tags, ""),
       ptm = paste(ptm, collapse = "; "))
}

# Same sequence with the single phosphate moved to another S or T
# (positional isomer), or NULL if no other site is available.
make_isomer <- function(pep) {
  n <- length(pep$residues)
  cand <- which(pep$residues[-n] %in% c("S", "T") & pep$tags[-n] == "")
  if (length(cand) == 0) return(NULL)
  pep$tags[pep$tags == tag_phos] <- ""
  pep$tags[pick_one(cand)] <- tag_phos
  pep
}

# ---------------------------------------------------------------------------- #
# --- Global peptide pool ---------------------------------------------------- #
# ---------------------------------------------------------------------------- #

pep_list <- list()   # one entry per unique modified peptide
map_list <- list()   # one entry per peptide-protein assignment

add_to_pool <- function(pep, p) {
  id <- length(pep_list) + 1
  len <- length(pep$residues)
  pep_list[[id]] <<- data.frame(
    pep_id = id,
    modified = paste0(pep$residues, pep$tags, collapse = ""),
    sequence = paste(pep$residues, collapse = ""),
    length = len,
    n_phos = sum(pep$tags == tag_phos),
    ptm = pep$ptm,
    mass = round(sum(aa_mass[pep$residues]) + 18.01056 +
                   sum(mod_mass[pep$tags[pep$tags != ""]]), 4),
    gene = prot$gene[p],
    stringsAsFactors = FALSE
  )
  add_mapping(id, p, len)
  id
}

add_mapping <- function(id, p, len) {
  map_list[[length(map_list) + 1]] <<- data.frame(
    pep_id = id,
    prot_idx = p,
    start = sample(2:(prot$length[p] - len), 1),
    prev_aa = pick_one(c("K", "R")),
    next_aa = pick_one(c(body_aa, "K", "R")),
    primary = !any(vapply(map_list, function(m) m$pep_id == id, logical(1))),
    stringsAsFactors = FALSE
  )
}

for (p in seq_len(nrow(prot))) {
  is_g3bp1 <- prot$gene[p] == "G3bp1"
  n_pep <- if (is_g3bp1) 8 else min(40, 2 + rpois(1, prot$length[p] / 100))
  for (k in seq_len(n_pep)) {
    n_phos <- if (is_g3bp1) sample(1:2, 1, prob = c(0.7, 0.3)) else
      sample(0:3, 1, prob = c(0.15, 0.60, 0.18, 0.07))
    pep <- make_peptide(n_phos)
    add_to_pool(pep, p)
    # Occasional positional isomer of a singly phosphorylated peptide
    if (n_phos == 1 && runif(1) < 0.04) {
      iso <- make_isomer(pep)
      if (!is.null(iso)) add_to_pool(iso, p)
    }
  }
}

pep <- do.call(rbind, pep_list)
stopifnot(!anyDuplicated(pep$modified))

# Shared peptides: assign some peptides to a second, related protein.
share_pairs <- list(c("Tuba1a", "Tuba4a"), c("Tubb5", "Tubb3"))
for (pair in share_pairs) {
  p_from <- which(prot$gene == pair[1])
  p_to <- which(prot$gene == pair[2])
  ids <- pep$pep_id[pep$gene == pair[1] & pep$n_phos > 0]
  for (id in head(ids, 3)) add_mapping(id, p_to, pep$length[id])
}

map <- do.call(rbind, map_list)
map$end <- map$start + pep$length[map$pep_id] - 1
map <- map[order(map$pep_id, !map$primary), ]

# PEAKS-style accession string; shared peptides list all proteins with ":"
pep$accession <- vapply(pep$pep_id, function(id) {
  paste(prot$peaks_acc[map$prot_idx[map$pep_id == id]], collapse = ":")
}, character(1))
pep$shared <- grepl(":", pep$accession)

n_pep <- nrow(pep)
cat("Peptide pool:", n_pep, "peptides from", nrow(prot), "proteins\n")

# Effects shared across stress conditions (to produce overlap between conditions)
global_class <- sample(c("none", "up", "down"), n_pep, replace = TRUE,
                       prob = c(0.75, 0.15, 0.10))
global_eff <- ifelse(global_class == "up", rnorm(n_pep, 2, 0.8),
                     ifelse(global_class == "down", rnorm(n_pep, -2, 0.8), 0))
base_log2 <- rnorm(n_pep, 21, 2)

# ---------------------------------------------------------------------------- #
# --- Helpers ---------------------------------------------------------------- #
# ---------------------------------------------------------------------------- #

nonzero_mean <- function(m) {
  apply(m, 1, function(r) if (any(r > 0)) mean(r[r > 0]) else 0)
}
ratio_profile <- function(m) {
  apply(m, 1, function(r) paste(sprintf("%.2f", r / max(r)), collapse = ":"))
}
max_ratio <- function(m) {
  apply(m, 1, function(r) { r <- r[r > 0]; round(max(r) / min(r), 2) })
}
cv_percent <- function(m) {
  apply(m, 1, function(r) {
    r <- r[r > 0]
    if (length(r) < 2) NA_real_ else round(100 * stats::sd(r) / mean(r), 2)
  })
}

# ---------------------------------------------------------------------------- #
# --- Simulate one condition ------------------------------------------------- #
# ---------------------------------------------------------------------------- #

simulate_condition <- function(cfg) {
  is_g3bp1 <- pep$gene == "G3bp1"
  included <- runif(n_pep) < 0.8 | is_g3bp1

  # True log2 fold changes: shared component plus condition-specific noise
  true_lfc <- runif(1, 0.5, 1.2) * global_eff + rnorm(n_pep, 0, 0.4)
  sd_rep <- runif(n_pep, 0.15, 0.5)

  # A few very strong changes, to exercise the plot cut-offs
  candidates <- which(included & pep$n_phos > 0 & !is_g3bp1)
  strong <- sample(candidates, 4)
  true_lfc[strong] <- c(3.5, -3.5, 4, -3)
  sd_rep[strong] <- 0.03
  extreme <- sample(setdiff(candidates, strong), 2)
  true_lfc[extreme] <- c(6.5, -6)

  log_ctrl <- matrix(rnorm(n_pep * 3, base_log2, sd_rep), ncol = 3)
  log_exp  <- matrix(rnorm(n_pep * 3, base_log2 + true_lfc, sd_rep), ncol = 3)
  areas <- signif(2^cbind(log_ctrl, log_exp), 6)

  # Detection patterns: all six samples, only control, only stress, partial
  pattern <- sample(c("all", "only_ctrl", "only_exp", "partial"), n_pep,
                    replace = TRUE, prob = c(0.84, 0.05, 0.05, 0.06))
  pattern[is_g3bp1 | seq_len(n_pep) %in% c(strong, extreme)] <- "all"
  areas[pattern == "only_ctrl", 4:6] <- 0
  areas[pattern == "only_exp", 1:3] <- 0
  for (i in which(pattern == "partial")) {
    areas[i, sample.int(6, sample(1:2, 1))] <- 0
  }

  # Significance (-10lgP): Welch t-test where all six samples have values,
  # otherwise a random value. This approximates, but does not reproduce, the PEAKS statistics.
  sig <- rep(NA_real_, n_pep)
  idx_all <- which(pattern == "all")
  sig[idx_all] <- apply(log2(areas[idx_all, , drop = FALSE]), 1, function(r) {
    -10 * log10(stats::t.test(r[1:3], r[4:6])$p.value)
  })
  sig[is.na(sig)] <- runif(sum(is.na(sig)), 5, 50)
  sig <- round(sig, 2)

  grp <- cbind(signif(nonzero_mean(areas[, 1:3, drop = FALSE]), 6),
               signif(nonzero_mean(areas[, 4:6, drop = FALSE]), 6))

  pep_stats <- data.frame(
    pep_id = pep$pep_id,
    sig = sig,
    quality = round(runif(n_pep, 0.3, 1), 4),
    lgp = round(runif(n_pep, 20, 120), 2),
    ppm = round(runif(n_pep, -3, 3), 1),
    sample_profile = ratio_profile(areas),
    group_profile = ratio_profile(grp),
    avg_area = signif(rowMeans(areas), 6),
    max_ratio = max_ratio(areas),
    rt = round(runif(n_pep, 10, 120), 2),
    cv = cv_percent(areas),
    n_vector = rowSums(areas > 0),
    stringsAsFactors = FALSE
  )

  sample_names <- c(paste0(cfg[["ctrl_sample"]], "_", 1:3),
                    paste0(cfg[["exp_sample"]], "_", 1:3))
  group_names <- c(cfg[["ctrl_group"]], cfg[["exp_group"]])
  inc <- which(included)

  # --- lfq.peptides.csv ----------------------------------------------------- #
  peptides <- data.frame(
    pep$modified[inc], pep_stats$sig[inc], pep_stats$quality[inc],
    pep_stats$lgp[inc], pep_stats$ppm[inc],
    areas[inc, , drop = FALSE], pep_stats$sample_profile[inc],
    grp[inc, , drop = FALSE], pep_stats$group_profile[inc],
    pep_stats$avg_area[inc], pep_stats$max_ratio[inc], pep_stats$rt[inc],
    pep_stats$n_vector[inc], pep$accession[inc], pep$ptm[inc],
    stringsAsFactors = FALSE
  )
  names(peptides) <- c("Peptide", "Significance", "Quality", "-10LgP", "Avg. ppm",
                       paste("Area", sample_names), "Sample Profile (Ratio)",
                       paste("Area", group_names), "Group Profile (Ratio)",
                       "Avg. Area", "Max Ratio", "RT Mean", "#Vector",
                       "Accession", "PTM")

  # --- lfq.proteins.csv ----------------------------------------------------- #
  map_inc <- map[map$pep_id %in% inc, ]
  prot_ids <- unique(map_inc$prot_idx)
  prot_rows <- lapply(prot_ids, function(p) {
    m <- map_inc[map_inc$prot_idx == p, ]
    ids <- m$pep_id
    a <- colSums(areas[ids, , drop = FALSE])
    covered <- unique(unlist(mapply(seq, m$start, m$end, SIMPLIFY = FALSE)))
    ptms <- unique(unlist(strsplit(pep$ptm[ids], "; ")))
    list(p = p, areas = a,
         coverage = round(100 * length(covered) / prot$length[p], 1),
         n_peptides = length(ids), n_unique = sum(!pep$shared[ids]),
         ptm = paste(sort(ptms[ptms != ""]), collapse = "; "))
  })
  prot_areas <- do.call(rbind, lapply(prot_rows, `[[`, "areas"))
  prot_grp <- cbind(signif(nonzero_mean(prot_areas[, 1:3, drop = FALSE]), 6),
                    signif(nonzero_mean(prot_areas[, 4:6, drop = FALSE]), 6))
  p_idx <- vapply(prot_rows, `[[`, numeric(1), "p")
  ord <- order(-rowSums(prot_areas))
  protein_group <- integer(length(p_idx))
  protein_group[ord] <- seq_along(ord)

  proteins <- data.frame(
    protein_group, TRUE, prot$peaks_acc[p_idx], prot$gene[p_idx],
    round(runif(length(p_idx), 0, 60), 2),
    vapply(prot_rows, `[[`, numeric(1), "coverage"),
    vapply(prot_rows, `[[`, numeric(1), "n_peptides"),
    vapply(prot_rows, `[[`, numeric(1), "n_unique"),
    vapply(prot_rows, `[[`, character(1), "ptm"),
    prot_areas, ratio_profile(prot_areas), prot_grp, ratio_profile(prot_grp),
    prot$mass[p_idx], prot$description[p_idx],
    stringsAsFactors = FALSE
  )
  names(proteins) <- c("Protein Group", "Top", "Accession", "Gene", "Significance",
                       "Coverage (%)", "#Peptides", "#Unique", "PTM",
                       paste(sample_names, "Area"), "Sample Profile (Ratio)",
                       paste(group_names, "Area"), "Group Profile (Ratio)",
                       "Avg. Mass", "Description")
  proteins <- proteins[ord, ]

  # --- lfq.protein-peptides.csv --------------------------------------------- #
  # Two phosphopeptides are left out, so that the pipeline's handling of
  # peptides without a start position is exercised.
  no_start <- sample(inc[pep$n_phos[inc] > 0 & !pep$shared[inc] & !is_g3bp1[inc]], 2)
  mp <- map_inc[!map_inc$pep_id %in% no_start, ]
  ids <- mp$pep_id
  prot_pos <- match(mp$prot_idx, p_idx)

  protein_peptides <- data.frame(
    protein_group[prot_pos], prot$peaks_acc[mp$prot_idx], prot$gene[mp$prot_idx],
    prot$description[mp$prot_idx],
    paste0(mp$prev_aa, ".", pep$modified[ids], ".", mp$next_aa),
    areas[ids, , drop = FALSE], pep_stats$sample_profile[ids],
    grp[ids, , drop = FALSE], pep_stats$group_profile[ids],
    pep$ptm[ids], pep_stats$sig[ids], pep_stats$max_ratio[ids], pep_stats$rt[ids],
    pep_stats$cv[ids], pep_stats$n_vector[ids], mp$start, mp$end, TRUE,
    pep_stats$ppm[ids], pep_stats$avg_area[ids], pep$mass[ids],
    vapply(prot_rows, `[[`, numeric(1), "coverage")[prot_pos],
    vapply(prot_rows, `[[`, numeric(1), "n_peptides")[prot_pos],
    vapply(prot_rows, `[[`, numeric(1), "n_unique")[prot_pos],
    stringsAsFactors = FALSE
  )
  names(protein_peptides) <- c("Protein Group", "Accession", "Gene", "Description",
                               "Peptide", paste(sample_names, "Area"),
                               "Sample Profile (Ratio)", paste(group_names, "Area"),
                               "Group Profile (Ratio)", "PTM", "Significance",
                               "Max Ratio", "RT Mean", "CV", "#Vector", "Start",
                               "End", "USED", "Avg. ppm", "Avg. Area", "Avg. Mass",
                               "Coverage (%)", "#Peptides", "#Unique")

  # --- Write ---------------------------------------------------------------- #
  dir_out <- file.path(out_root, cfg[["folder"]])
  dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(add_data_type(peptides), file.path(dir_out, "lfq.peptides.csv"),
                   row.names = FALSE, na = "")
  utils::write.csv(add_data_type(proteins), file.path(dir_out, "lfq.proteins.csv"),
                   row.names = FALSE, na = "")
  utils::write.csv(add_data_type(protein_peptides), file.path(dir_out, "lfq.protein-peptides.csv"),
                   row.names = FALSE, na = "")
  writeLines(c("SYNTHETIC DATA. These files were generated by",
               "synthetic_data/generate_synthetic_data.R and contain no measured values."),
             file.path(dir_out, "README_SYNTHETIC_DATA.txt"))

  cat(sprintf("%-9s peptides %d (all %d, only control %d, only stress %d, partial %d), proteins %d\n",
              cfg[["folder"]], length(inc),
              sum(pattern[inc] == "all"), sum(pattern[inc] == "only_ctrl"),
              sum(pattern[inc] == "only_exp"), sum(pattern[inc] == "partial"),
              length(p_idx)))
}

for (cfg in conditions) simulate_condition(cfg)

# ---------------------------------------------------------------------------- #
# --- Reference lists used by the pipeline ----------------------------------- #
# ---------------------------------------------------------------------------- #

# SwissProt priority list: only the reviewed accessions used here.
utils::write.csv(
  add_data_type(data.frame(SwissProt = sort(prot$accession[prot$reviewed == "reviewed"]),
                           stringsAsFactors = FALSE)),
  file.path(out_root, "Rat_SP_for_priority.txt"), row.names = FALSE, quote = FALSE)

cat("Done. Files written to", normalizePath(out_root), "\n")
