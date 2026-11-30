# Phosphoproteomics of stress in PC12 neurons

An R pipeline that turns PEAKS Online label-free quantification exports into
annotated phosphosite tables and figures, demonstrated here on synthetic data
for PC12 neurons exposed to heat shock, H₂O₂, arsenite and dexamethasone.

![Workflow: PC12 cells, neuronal differentiation, stress or control, cell lysis, protein digestion, phosphopeptide enrichment, mass spectrometry, PEAKS Online, this pipeline, figures](figures/workflow_scheme.svg)

> **All results shown below are from synthetic data.** The experimental data are
> unpublished; the example data in `synthetic_data/` have the same format but
> random values.

## Volcano plots (synthetic data)

![Volcano plots for heat shock, H2O2, arsenite and dexamethasone, synthetic data](figures/volcano_plots.png)

## Shared regulated phosphosites (synthetic data)

Lighter colours: upregulated; darker colours: downregulated. The pipeline also
writes the members of each intersection to Excel files.

![Venn diagrams of upregulated and downregulated phosphosites across the four conditions, synthetic data](figures/venn_phosphosites.png)

## Phosphosite profile of G3bp1 (synthetic data)

![Log2 fold change of each G3bp1 phosphosite along the protein sequence for the four conditions, synthetic data](figures/phosphoprofile_G3bp1.png)

## How to run

Requires R (tested with 4.5.1) and the packages listed under
[Requirements](#requirements). Run from the repository folder, for example as
an RStudio project.

```r
# All conditions, then the combined plots
source("run_all_experiments.R")

# One condition: HS, H2O2, Arsenite or DEX
Sys.setenv(EXPERIMENT_CHOICE = "H2O2")
source("phosphoproteomics_PEAKS_Online.R")

# Venn diagrams and intersection lists (after run_all_experiments.R)
source("Venn_diagrams/plot_venn_output_intersection_lists.R")
```

From the command line:

```
Rscript run_all_experiments.R
Rscript phosphoproteomics_PEAKS_Online.R H2O2
Rscript figures/make_figures.R                  # README figures
Rscript -e 'testthat::test_dir("tests/testthat")'  # unit tests
Rscript tests/regression/run_regression.R       # regression test
```

The data folder, thresholds and conditions are set in
`experiment_config.yaml`. By default the pipeline reads `synthetic_data/`; for
real PEAKS Online exports, set `data_dir: "."` (or the environment variable
`PHOSPHO_DATA_DIR`) and place one folder per condition (for example
`HS_phosph/`) with `lfq.peptides.csv`, `lfq.proteins.csv` and
`lfq.protein-peptides.csv`. Results are written to
`<condition>/output_0.05sign_2fold/` in the data folder.

## Methods

Full description: [docs/methods.md](docs/methods.md).

- **Samples:** PC12 cells after neuronal differentiation, exposed to heat
  shock, H₂O₂, arsenite or dexamethasone, each with its own control; three
  replicates per group; trypsin/Lys-C digestion, TiO₂ phosphopeptide
  enrichment, mass spectrometry.
- **PEAKS Online 13:** identification against the UniProt rat proteome,
  peptide FDR 1%, ID-directed label-free quantification with TIC
  normalisation, ANOVA significance.
- **This pipeline:** phosphopeptide filtering, mapping of phosphosites to
  protein positions, detection classes (all samples, control only, stress
  only), and classification as up- or downregulated by fold change (≥ 2 or
  ≤ 0.5) and PEAKS significance (p < 0.05). Optional normalisation to protein
  abundance with Welch's t-test.
- **Protein groups:** about 150 human stress-granule-associated proteins
  (Markmiller et al., 2018; Youn et al., 2018), mapped to 373 rat gene entries;
  microtubule-system proteins by name patterns.

## Limitations

- p-values are unadjusted; the analysis is exploratory.
- No phosphosite localisation score threshold was applied.
- Peptides with one or two missing values in a group are excluded by design.
- Sites of multiply phosphorylated peptides carry the peptide-level fold
  change.
- The pipeline expects the PEAKS Online export layout described in the
  methods.
- The figures illustrate the pipeline only; synthetic values carry no
  biological meaning.

## Skills shown

- **Proteomics data processing:** PEAKS Online exports, phosphosite mapping,
  detection classes, protein-abundance normalisation.
- **R programming:** modular functions, `dplyr`/`tidyr` data handling,
  configuration in YAML, command-line and interactive use.
- **Statistics and visualisation:** fold-change and significance thresholds,
  Welch's t-test, volcano plots, Venn diagrams, profiles and heatmaps with
  `ggplot2` and `patchwork`.
- **Reproducibility and testing:** a seeded synthetic data generator, unit
  tests with `testthat`, and a regression test that compares the refactored
  code with the original scripts and lists every intended difference.

## Use of AI

Claude Code (Anthropic) was used as a coding assistant to prepare this
repository for publication: the synthetic data generator, the refactoring into
functions, the unit and regression tests, the figures and the documentation.
The analysis design, the original pipeline and the PEAKS Online processing are
the author's work; the author directed and reviewed all changes.

## Repository structure

```
phosphoproteomics_PEAKS_Online.R   analysis of one condition
run_all_experiments.R              all conditions and combined plots
Venn_diagrams/                     Venn diagrams and intersection lists
experiment_config.yaml             data folder, thresholds, conditions
R/                                 pipeline functions
synthetic_data/                    synthetic example data and generator
figures/                           README figures and workflow scheme
docs/methods.md                    methods
tests/                             unit tests and regression test
```

## Requirements

Tested with R 4.5.1 (Windows, x86_64) and the package versions below (from
`sessionInfo()`). Other recent versions are likely to work.

| Package | Version | Source |
|---|---|---|
| Biostrings | 2.76.0 | Bioconductor |
| dplyr | 1.1.4 | CRAN |
| ggplot2 | 4.0.1 | CRAN |
| ggrepel | 0.9.6 | CRAN |
| ggvenn | 0.1.19 | CRAN |
| gplots | 3.3.0 | CRAN |
| httr | 1.4.7 | CRAN |
| magrittr | 2.0.3 | CRAN |
| matrixTests | 0.2.3.1 | CRAN |
| patchwork | 1.3.2 | CRAN |
| pheatmap | 1.0.13 | CRAN |
| plyr | 1.8.9 | CRAN |
| qdap | 2.4.6 | CRAN |
| readr | 2.1.6 | CRAN |
| readxl | 1.4.5 | CRAN |
| scales | 1.4.0 | CRAN |
| svglite | 2.2.2 | CRAN |
| testthat | 3.3.0 | CRAN (tests only) |
| tidyr | 1.3.1 | CRAN |
| writexl | 1.5.4 | CRAN |
| xml2 | 1.5.0 | CRAN |
| yaml | 2.3.10 | CRAN |

```r
install.packages(c("dplyr", "ggplot2", "ggrepel", "ggvenn", "gplots", "httr",
                   "magrittr", "matrixTests", "patchwork", "pheatmap", "plyr",
                   "qdap", "readr", "readxl", "scales", "svglite", "testthat",
                   "tidyr", "writexl", "xml2", "yaml", "BiocManager"))
BiocManager::install("Biostrings")
```

The regression test additionally needs git and the packages of the original
scripts (tidyverse, data.table, limma, plotly, RColorBrewer, gghighlight, qpcR,
rstudioapi).

## Author

Nataliya Trushina  
Email: nataliya.trushin@uni-osnabrueck.de

## License

This project is licensed under the MIT License. See below for details.

---

MIT License

Copyright (c) 2025 Nataliya Trushina

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
