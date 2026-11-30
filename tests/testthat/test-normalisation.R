# Normalised branch of summarise_detection() (norm_opt = "norm").
# The fixture is a minimal proteome table in which columns 16 and 17 hold the
# group areas of control and experiment, as expected by the pipeline:
# TEST1 control 1000, experiment 2000; TEST2 control 4000, experiment 1000.

proteome_file <- test_path("fixtures", "proteome_lfq.proteins.csv")
prot <- list(TEST1 = c(control = 1000, exp = 2000), TEST2 = c(control = 4000, exp = 1000))

make_peptides <- function() {
  data.frame(
    Accession = c("TEST1|TEST1_RAT", "TEST2|TEST2_RAT", "TEST1|TEST1_RAT", "TEST1|TEST1_RAT"),
    Uniprot_accession = c("TEST1", "TEST2", "TEST1", "TEST1"),
    PhosPep = c("PEPpTIDEK", "SAMpSLER", "AApSTK", "GGpSAK"),
    Phosphopeptide = c("PEPT(+79.97)IDEK", "SAMS(+79.97)LER", "AAS(+79.97)TK", "GGS(+79.97)AK"),
    Gene = "Test",
    Description = "Test protein ",
    Phosphosite = c("T14", "S30", "S7", "S50"),
    # Rows 1-2: unequal variances between groups (Welch and Student differ).
    # Row 3: detected only in control. Row 4: phosphopeptide doubles exactly as
    # its protein does (TEST1: 1000 -> 2000), so the normalised change is zero.
    control_1 = c(100, 1000, 50, 100), control_2 = c(110, 1100, 60, 120), control_3 = c(105, 900, 55, 140),
    exp_1 = c(400, 300, 0, 200), exp_2 = c(900, 310, 0, 240), exp_3 = c(200, 290, 0, 280),
    FC = NA_real_, logFC = NA_real_, Significance = 0
  )
}

run_norm <- function() suppressMessages(summarise_detection(make_peptides(), "norm", proteome_file))

test_that("each group is divided by the protein abundance of the same group", {
  res <- run_norm()
  dat <- make_peptides()
  for (i in c(1, 2, 4)) {
    row <- res[res$Phosphosite == dat$Phosphosite[i], ]
    p <- prot[[dat$Uniprot_accession[i]]]
    ctrl <- unlist(dat[i, c("control_1", "control_2", "control_3")]) / p[["control"]]
    exp <- unlist(dat[i, c("exp_1", "exp_2", "exp_3")]) / p[["exp"]]
    expect_equal(row$FC, mean(exp) / mean(ctrl))
    expect_equal(row$logFC, log2(mean(exp) / mean(ctrl)))
  }
  # A phosphopeptide that changes exactly as its protein shows no change
  expect_equal(res$logFC[res$Phosphosite == "S50"], 0)
  # Not the raw ratio: protein abundance changes for TEST1 and TEST2
  expect_false(isTRUE(all.equal(res$FC[res$Phosphosite == "T14"], mean(c(400, 900, 200)) / mean(c(100, 110, 105)))))
})

test_that("the normalised branch uses Welch's t-test on log2 normalised intensities", {
  res <- run_norm()
  dat <- make_peptides()
  for (i in 1:2) {
    row <- res[res$Phosphosite == dat$Phosphosite[i], ]
    p <- prot[[dat$Uniprot_accession[i]]]
    ctrl <- log2(unlist(dat[i, c("control_1", "control_2", "control_3")]) / p[["control"]])
    exp <- log2(unlist(dat[i, c("exp_1", "exp_2", "exp_3")]) / p[["exp"]])
    p_welch <- stats::t.test(ctrl, exp, var.equal = FALSE)$p.value
    p_student <- stats::t.test(ctrl, exp, var.equal = TRUE)$p.value
    expect_equal(row$Significance_new, -10 * log10(p_welch))
    expect_false(isTRUE(all.equal(row$Significance_new, -10 * log10(p_student))))
  }
})

test_that("peptides detected only in control are kept without a new test", {
  res <- run_norm()
  expect_equal(nrow(res[res$Detected == "In all samples", ]), 3)
  only_control <- res[res$Detected == "Unique in control", ]
  expect_equal(only_control$Phosphosite, "S7")
  expect_true(is.na(only_control$Significance_new))
})
