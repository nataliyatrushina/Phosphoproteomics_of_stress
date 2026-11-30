# Regression test

Checks that the refactored pipeline gives the same results as the original
scripts on the synthetic data, apart from intended changes.

## Running

From the repository folder:

```
Rscript tests/regression/run_regression.R
```

The original scripts are taken from the git branch `main` (another reference
can be set with the environment variable `REGRESSION_REF`). Both versions are
run on identical copies of `synthetic_data/` in `tests/regression/work/`,
which is ignored by git. The script exits with an error if any unexpected
difference is found.

The original code runs unchanged, except that calls to `setwd()` (which
requires RStudio) and `install.packages()` are skipped. DEX is removed from the
configuration used for the original code, because the original scripts stop
with an error when a configured condition has no data.

## What is compared

For HS, H2O2 and arsenite:

- the names of all output files;
- the annotated dataset (`Dataset_processesed_annotated_for_iGPS_and_KEA2_full.xlsx`);
- the content of every plot (computed layer data, axis ranges and labels):
  four volcano plots, the microtubule-system volcano plot and the phosphosite
  profile;
- the row clustering of the heatmap.

Across experiments: the combined figures of `run_all_experiments.R` (byte
comparison) and the upregulated Venn diagrams and intersection tables.

Normalised branch (`norm_opt = "norm"`): HS is run a second time in separate
folders. No synthetic proteome export exists, so the synthetic HS protein table
without its PTM column serves as proteome input; this places the control and
experiment group areas in columns 16 and 17, where the pipeline reads them.
The same items are compared, and the script reports which test the Bartlett
pre-test of the original code selected.

Text-label positions from `ggrepel` are random at drawing time and are not
compared.

## Intended differences

| Item | Change |
|---|---|
| Phosphosite profile | The title names the selected gene instead of "MAP1B" (the title is not displayed). The x-axis ends at the last phosphosite rounded up to 50 residues instead of the fixed limit 466; a fixed limit can be set with `profile_length` in `experiment_config.yaml`. |
| Combined profile figure | Follows from the profile change. |
| Venn diagrams | Downregulated diagrams and tables are produced in addition to the upregulated ones. |
| Normalised branch: protein normalisation | Control intensities are divided by the control protein area and stress intensities by the stress protein area. The original divided both groups by the same ratio, so the normalisation cancelled out. Fold changes, significance values, change classes and the plots that show them differ for peptides detected in all samples; peptides detected in one group only and the heatmap are unchanged. Covered by `test-normalisation.R`. |
| Normalised branch: statistical test | Welch's t-test is always used; the original chose between Welch's and Student's t-test with a Bartlett pre-test. Significance values, change classes and the plots that show them can differ. On the synthetic data the pre-test selects Welch's t-test, so the outputs are identical; the difference is covered by the unit test `test-normalisation.R`. |

## Fixes not visible in this comparison

| Fix | Reason | Covered by |
|---|---|---|
| `NEWGENE_` entries of the stress-granule list now match gene names | The synthetic data contain no `NEWGENE_` genes | Unit test `test-processing.R` |
| Conditions without data are skipped | Handled by removing DEX for the original | Run of `run_all_experiments.R` |
| `EXPERIMENT_CHOICE`, no `setwd()`, packages called by namespace | Affect how the scripts are run, not the results | Run of the refactored scripts |

Other differences in behaviour: outputs of `run_all_experiments.R` and of the
Venn script are written to the data folder; plots are printed only in
interactive sessions, so `Rscript` no longer creates `Rplots.pdf`.
