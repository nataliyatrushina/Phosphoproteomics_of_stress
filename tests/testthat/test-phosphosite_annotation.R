pep <- "TSSRES(+79.97)LNQVDLDCAVATFDPPS(+79.97)"

test_that("phosphomarks are positions within the unmodified peptide", {
  expect_equal(get_list_phosphomarks(pep), "6, 23")
  expect_equal(get_list_phosphomarks("PEPT(+79.97)IDEK"), "4")
})

test_that("phosphosites are positions within the protein", {
  expect_equal(get_list_phosphosites(pep, 10), "15, 32")
  expect_equal(get_list_phosphosites(pep, 1), "6, 23")
  expect_equal(get_list_phosphosites(pep, ""), "")
})

test_that("residues and site labels are combined correctly", {
  expect_equal(get_list_residues("TSSRESLNQVDLDCAVATFDPPS", "6, 23"), "SS")
  expect_equal(paste_phosphosites("S, T", "10, 15"), c("S10", "T15"))
})
