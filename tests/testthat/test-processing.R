test_that("gene lists use the same underscore convention as the pipeline", {
  expect_equal(normalise_gene_names(c("NEWGENE_1306714", "G3bp1")),
               c("NEWGENE-1306714", "G3bp1"))
})

test_that("changes are classified with the significance and fold-change cut-offs", {
  dat <- data.frame(
    Phosphosite = c("S10", "S20, T25", "S30", "S40", "S50"),
    Gene = "Gene1",
    FC = c(3, 0.25, 3, 0, Inf),
    logFC = log2(c(3, 0.25, 3, 0, Inf)),
    Significance = c(20, 20, 10, 20, 20),
    Detected = c("In all samples", "In all samples", "In all samples",
                 "Unique in control", "Unique in experiment")
  )
  res <- classify_changes(dat, Sign_cutoff = -10 * log10(0.05), FC_cutoff = 2, "HS")
  expect_equal(res$Change, c("upregulated", "downregulated", "downregulated",
                             "unchanged", "downregulated", "upregulated"))
  expect_equal(res$Gene_phosphosite, c("Gene1_S10", "Gene1_S20", "Gene1_T25",
                                       "Gene1_S30", "Gene1_S40", "Gene1_S50"))
  expect_true(all(res$Condition == "HS"))
})

test_that("values beyond the display cut-offs are drawn at the plot edge", {
  dat <- data.frame(Significance_new = c(10, 70), logFC = c(6, -6))
  res <- cut_for_plot(dat, cutoff_present_sign = 60, cutoff_present_FC = 5)
  expect_equal(res$Significance_new, c(10, Inf))
  expect_equal(res$logFC, c(Inf, -Inf))
})

test_that("the output folder name follows the original convention", {
  config <- list(data_dir = "d", settings = default_settings(),
                 experiments = list(HS = list(condition = "HS_phosph")))
  expect_equal(output_dir_for(config, "HS"), "d/HS_phosph/output_0.05sign_2fold")
  expect_equal(resolve_experiment(config, "HS_phosph"), "HS")
  expect_error(resolve_experiment(config, "XX"), "Unknown experiment")
})
