# Workspace layout shared by every script (R side; mirrors paths.py).
# The caller sets .COMMON_DIR (the directory of this file) before sourcing it.
# Default workspace: <repository>/workspace; override with HAIC_WORKSPACE.
REPO_ROOT <- normalizePath(file.path(.COMMON_DIR, ".."), winslash = "/")
WORKSPACE <- Sys.getenv("HAIC_WORKSPACE", unset = "")
if (!nzchar(WORKSPACE)) WORKSPACE <- file.path(REPO_ROOT, "workspace")
WORKSPACE <- normalizePath(WORKSPACE, winslash = "/", mustWork = FALSE)

DATA_DIR                <- file.path(WORKSPACE, "data")
TIDY_DIR                <- file.path(DATA_DIR, "tidy_data")
RAW_LAB_DIR             <- file.path(DATA_DIR, "raw_labs")
PUBLICATION_COHORTS_DIR <- file.path(DATA_DIR, "publication_cohorts")
EXTERNAL_DATA_DIR       <- file.path(DATA_DIR, "external")

RESULTS_DIR             <- file.path(WORKSPACE, "results")
FIGURES_DIR             <- file.path(WORKSPACE, "figures")
TABLES_DIR              <- file.path(WORKSPACE, "tables")
RCS_COHORT_DIR          <- file.path(WORKSPACE, "rcs_cohorts")
OUTPUT_DIR              <- file.path(WORKSPACE, "output")
EXTERNAL_DIR            <- file.path(WORKSPACE, "external_benchmark")
PUBLICATION_FIGURES_DIR <- file.path(WORKSPACE, "figures_publication")

PSM_MATCHED_IDS_DIR <- file.path(RESULTS_DIR, "psm_balance_tables_complete_8group")

for (.d in c(DATA_DIR, RESULTS_DIR, FIGURES_DIR, TABLES_DIR, RCS_COHORT_DIR, OUTPUT_DIR,
             EXTERNAL_DIR, file.path(EXTERNAL_DIR, "data"), file.path(EXTERNAL_DIR, "results"),
             file.path(EXTERNAL_DIR, "figures"), PUBLICATION_FIGURES_DIR))
  dir.create(.d, showWarnings = FALSE, recursive = TRUE)
