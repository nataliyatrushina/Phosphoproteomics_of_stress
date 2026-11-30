# Phosphoproteomics Stress Analysis

This project provides an R-based workflow for analyzing phosphoproteomics data exported from PEAKS® Online, focusing on the identification, annotation, and visualization of phosphopeptides under different stress conditions.

## Author
Nataliya Trushina  
Email: nataliya.trushin@uni-osnabrueck.de

## Project Overview
- **Main script:** `phosphoproteomics_PEAKS_Online.R`  
  Handles data import, processing, annotation, and visualization.
- **Functions:** `phospho_functions.R`  
  Contains custom functions for annotation and processing.
- **Experiment configuration:** `experiment_config.yaml`  
  Defines all experiment conditions and parameters.
- **Batch runner:** `run_all_experiments.R`  
  Automates analysis for all experiments listed in the YAML config.

## Folder Structure
- `HS_phosph/`, `Arsenite_phosph/`, `H2O2_phosph/`: Experiment-specific data folders (CSV files).
- Output folders are auto-generated per experiment and cutoff parameters.

## Getting Started
1. **Install R and required packages:**
   - Tested with R 4.5.1 (Windows, x86_64) and the package versions below
     (from `sessionInfo()`). Other recent versions are likely to work.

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

   - Install with:
     ```R
     install.packages(c("dplyr", "ggplot2", "ggrepel", "ggvenn", "gplots", "httr",
                        "magrittr", "matrixTests", "patchwork", "pheatmap", "plyr",
                        "qdap", "readr", "readxl", "scales", "svglite", "testthat",
                        "tidyr", "writexl", "xml2", "yaml", "BiocManager"))
     BiocManager::install("Biostrings")
     ```
2. **Configure experiments:**
   - Edit `experiment_config.yaml` to add or modify experiment conditions.
3. **Run analysis:**
   - For a single experiment: Edit the experiment choice in the main script or set the environment variable `EXPERIMENT_CHOICE`.
   - For batch analysis: Run `run_all_experiments.R` to process all experiments in the YAML config.

## Usage Examples
### Single Experiment
```R
# In R console or script
Sys.setenv(EXPERIMENT_CHOICE = "HS_phosph")
source("phosphoproteomics_PEAKS_Online.R")
```

### Batch Analysis
```R
# In R console or script
source("run_all_experiments.R")
```

## Output
- Results and plots are saved in output directories named by cutoff parameters and experiment type.
- Output includes annotated datasets and plots.

## Contact
For questions or collaboration, contact Nataliya Trushina at nataliya.trushin@uni-osnabrueck.de.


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
