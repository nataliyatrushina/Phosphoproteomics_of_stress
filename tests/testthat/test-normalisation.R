# Normalised branch of summarise_detection() (norm_opt = "norm").
# The fixture is a minimal proteome table in which columns 16 and 17 hold the
# group areas of control and experiment, as expected by the pipeline.

proteome_file <- test_path("fixtures", "proteome_lfq.proteins.csv")

make_peptides <- function() {
  data.frame(
    Accession = c("TEST1|TEST1_RAT", "TEST2|TEST2_RAT", "TEST1|TEST1_RAT"),
    Uniprot_accession = c("TEST1", "TEST2", "TEST1"),
    PhosPep = c("PEPpTIDEK", "SAMpSLER", "AApSTK"),
    Phosphopeptide = c("PEPT(+79.97)IDEK", "SAMS(+79.97)LER", "AAS(+79.97)TK"),
    Gene = c("Test1", "Test2", "Test1"),
    Description = c("Test protein 1 ", "Test protein 2 ", "Test protein 1 "),
    Phosphosite = c("T14", "S30", "S7"),
    # Unequal variances between the groups, so Welch and Student t-tests differ
    control_1 = c(100, 1000, 50), control_2 = c(110, 1100, 60), control_3 = c(105, 900, 55),
    exp_1 = c(400, 300, 0), exp_2 = c(900, 310, 0), exp_3 = c(200, 290, 0),
    FC = NA_real_, logFC = NA_real_, Significance = 0
  )
}

test_that("the normalised branch uses Welch's t-test on log2 intensities", {
  res <- suppressMessages(summarise_detection(make_peptides(), "norm", proteome_file))
  all_samples <- res[res$Detected == "In all samples", ]
  expect_equal(nrow(all_samples), 2)

  dat <- make_peptides()
  prot <- list(TEST1 = c(1000, 2000), TEST2 = c(4000, 1000))
  for (i in 1:2) {
    row <- all_samples[all_samples$Phosphosite == dat$Phosphosite[i], ]
    factor <- prot[[dat$Uniprot_accession[i]]][1] / prot[[dat$Uniprot_accession[i]]][2]
    ctrl <- log2(unlist(dat[i, c("control_1", "control_2", "control_3")]) / factor)
    exp <- log2(unlist(dat[i, c("exp_1", "exp_2", "exp_3")]) / factor)
    p_welch <- stats::t.test(ctrl, exp, var.equal = FALSE)$p.value
    p_student <- stats::t.test(ctrl, exp, var.equal = TRUE)$p.value
    expect_equal(row$Significance_new, -10 * log10(p_welch))
    expect_false(isTRUE(all.equal(row$Significance_new, -10 * log10(p_student))))
  }
})

test_that("peptides detected only in control are kept without a new test", {
  res <- suppressMessages(summarise_detection(make_peptides(), "norm", proteome_file))
  only_control <- res[res$Detected == "Unique in control", ]
  expect_equal(only_control$Phosphosite, "S7")
  expect_true(is.na(only_control$Significance_new))
})
