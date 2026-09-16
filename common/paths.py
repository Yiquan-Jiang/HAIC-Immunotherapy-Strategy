"""Workspace layout shared by every script (Python side; mirrors paths.R).

All inputs and outputs live under one workspace directory, which is never committed:

    <workspace>/data/                     analysis-ready inputs (see README "Required inputs")
    <workspace>/data/tidy_data/           baseline / imputed baseline / longitudinal tables
    <workspace>/data/raw_labs/            raw laboratory tables used for pre-immunotherapy labs
    <workspace>/data/publication_cohorts/ treatment-event tables used by several figures
    <workspace>/data/external/            external-centre analysis set (if provided separately)
    <workspace>/results/                  Stage 1 / subgroup result tables
    <workspace>/figures/                  Stage 1 / subgroup / timeline figures
    <workspace>/tables/                   Table 1 and baseline tables
    <workspace>/rcs_cohorts/              cohort tables built for the RCS interaction analyses
    <workspace>/output/                   RCS interaction, interaction-forest and TTE outputs
    <workspace>/external_benchmark/       external-centre benchmark data / results / figures
    <workspace>/figures_publication/      assembled main figures

Default workspace: <repository>/workspace. Override with the HAIC_WORKSPACE environment variable.
"""
import os

COMMON_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(COMMON_DIR)
WORKSPACE = os.environ.get("HAIC_WORKSPACE") or os.path.join(REPO_ROOT, "workspace")

DATA_DIR = os.path.join(WORKSPACE, "data")
TIDY_DIR = os.path.join(DATA_DIR, "tidy_data")
RAW_LAB_DIR = os.path.join(DATA_DIR, "raw_labs")
PUBLICATION_COHORTS_DIR = os.path.join(DATA_DIR, "publication_cohorts")
EXTERNAL_DATA_DIR = os.path.join(DATA_DIR, "external")

RESULTS_DIR = os.path.join(WORKSPACE, "results")
FIGURES_DIR = os.path.join(WORKSPACE, "figures")
TABLES_DIR = os.path.join(WORKSPACE, "tables")
RCS_COHORT_DIR = os.path.join(WORKSPACE, "rcs_cohorts")
OUTPUT_DIR = os.path.join(WORKSPACE, "output")
EXTERNAL_DIR = os.path.join(WORKSPACE, "external_benchmark")
PUBLICATION_FIGURES_DIR = os.path.join(WORKSPACE, "figures_publication")

# pairwise 1:1 PSM matched-ID tables written by 01_survival_comparison/01_propensity_score_matching.R
PSM_MATCHED_IDS_DIR = os.path.join(RESULTS_DIR, "psm_balance_tables_complete_8group")

for _d in (DATA_DIR, RESULTS_DIR, FIGURES_DIR, TABLES_DIR, RCS_COHORT_DIR, OUTPUT_DIR,
           EXTERNAL_DIR, os.path.join(EXTERNAL_DIR, "data"), os.path.join(EXTERNAL_DIR, "results"),
           os.path.join(EXTERNAL_DIR, "figures"), PUBLICATION_FIGURES_DIR):
    os.makedirs(_d, exist_ok=True)
