#!/usr/bin/env Rscript
# Install R dependencies required to reproduce the analyses.
# Tested on R >= 4.3.0 (survival 3.8; CRAN snapshot 2026-09-15).

cran_packages <- c(
  # Data wrangling
  "dplyr", "tidyr", "stringr", "purrr", "readr", "tibble", "forcats", "tidyverse",
  # Survival / causal inference
  "survival", "survminer", "survey", "rms", "MatchIt", "WeightIt", "CBPS", "cobalt",
  "PSweight", "cmprsk", "boot",
  # Modeling / regularization
  "glmnet",
  # Visualization
  "ggplot2", "gridExtra", "ggpubr", "patchwork", "scales", "ggrepel", "ggalluvial",
  # Reporting / tables
  "gtsummary", "officer", "flextable", "tableone",
  # I/O
  "openxlsx", "data.table"
)

installed <- installed.packages()[, "Package"]
to_install <- setdiff(cran_packages, installed)

if (length(to_install) > 0) {
  cat("Installing:", paste(to_install, collapse = ", "), "\n")
  install.packages(to_install, repos = "https://cloud.r-project.org/")
} else {
  cat("All required R packages are already installed.\n")
}
