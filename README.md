# HAIC-Immunotherapy-Strategy

Analysis code for the manuscript

> *Deferred Immunotherapy Following Induction Arterial Chemotherapy for High-risk Unresectable Hepatocellular Carcinoma: A Biomarker-Guided Strategy from a 10-Year Real-World Cohort*

Sun Yat-sen University Cancer Center, 2016–2025.

---

## Abstract

**Purpose:** Immune checkpoint inhibitor (ICI) plus antiangiogenic therapy is less effective in high-risk
unresectable hepatocellular carcinoma (HCC), a common phenotype that randomized trials underrepresent.
Treatment allocation for this population remains controversial. We propose a strategy of induction hepatic
arterial infusion chemotherapy (HAIC) with deferred immune checkpoint inhibitor (ICI) and antiangiogenic,
using dynamic biomarkers to guide when treatment is added.

**Methods:** We studied 3,579 patients with unresectable high-risk HCC treated at Sun Yat-sen University
Cancer Center (2016–2025): 3,133 received first-line HAIC, classified into seven groups by systemic-therapy
type (ICI, antiangiogenic, or combination) and timing (deferred, or concurrent to HAIC), and 446 received
systemic therapy alone. OS was compared and a biomarker-guided strategy was tested by target trial emulation.

**Results:** HAIC-based strategy was associated with longer OS than systemic therapy alone (HR 0.29-0.68).
Among all patterns, HAIC deferred ICI showed the longest OS versus HAIC alone (HR, 0.53; 95% CI, 0.40-0.70;
P < .001), followed by deferred ICI + antiangiogenic (HR, 0.64; 0.51-0.82; P < .001). Notably, deferred ICI
was associated with longer OS than concurrent ICI in the extrahepatic metastasis subgroup (HR, 0.41;
0.21-0.80; P = .009). Patients with insufficient AFP, PIVKA-II or PLR decline after induction HAIC derived a
larger OS benefit from ICI-based therapy. In target trial emulations, biomarker-guided deferred strategies
were associated with longer OS than early combination (deferred ICI: HR, 0.66; 0.46-0.93; P = .02; deferred
ICI + antiangiogenic: HR, 0.65; 0.51-0.83; P < .001), whereas deferred ICI versus deferred ICI +
antiangiogenic showed no detectable OS difference (HR, 0.62; 0.30-1.29; P = .20).

**Conclusion:** Biomarker-guided deferred ICI following HAIC was associated with significantly longer OS
than early combination in high-risk HCC; routine early antiangiogenic addition was not associated with
longer OS.

### Treatment groups

| Group token (in data files) | Reader-facing name | N |
| --- | --- | --- |
| `HAIC_alone` | HAIC alone | 869 |
| `HAIC+I_concurrent` | HAIC concurrent ICI | 229 |
| `HAIC_then_I` | HAIC deferred ICI | 127 |
| `HAIC+T_concurrent` | HAIC concurrent antiangiogenic | 305 |
| `HAIC_then_T` | HAIC deferred antiangiogenic | 192 |
| `HAIC+I+T_concurrent` | HAIC concurrent ICI + antiangiogenic | 1,233 |
| `HAIC_then_I+T` | HAIC deferred ICI + antiangiogenic | 178 |
| `Systemic_I+T` | Systemic ICI + antiangiogenic (no HAIC) | 446 |

"Concurrent" = systemic therapy started within 14 days of the first HAIC; "deferred" = started
≥ 42 days after it. Names and colours come from one place: `common/group_names.*` and `common/palette.*`.

---

## Repository layout

```
HAIC-Immunotherapy-Strategy/
├── run_pipeline.py                  runs all 73 analysis steps in dependency order and checks their outputs
├── common/
│   ├── paths.py / paths.R           directory layout shared by every script
│   ├── group_names.py / .R          treatment-group names (single source of truth)
│   ├── palette.py / .R              colours
│   └── figure_utils.py              panel-stacking helpers for the assembled figures
│
├── 01_survival_comparison/          Stage 1 — overall survival across the eight strategies
│   ├── 01_propensity_score_matching.R          28 pairwise 1:1 nearest-neighbour PSM
│   ├── 02_iptw_cbps_survival.R                 CBPS inverse-probability weighting, weighted KM / RMST
│   ├── 03_kaplan_meier_curves.py               KM curves (unweighted / IPTW)
│   ├── 04_kaplan_meier_matched_pairs.py        KM curves within matched pairs
│   ├── 05_rmst_and_landmark.py                 RMST forest and 42-day landmark analysis
│   ├── 06_forest_vs_systemic_therapy.py        HRs versus the systemic-only comparator
│   ├── 07_overlap_weighting_pairwise.R         overlap weighting (ATO) versus a reference arm
│   ├── 08_forest_overlap_weighting.py          overlap-weighted forest plot
│   ├── 09_forest_overlap_weighting_thumbnail.py
│   ├── 10_kaplan_meier_overlap_weighting.py    overlap-weighted KM versus the systemic comparator
│   ├── 11_baseline_tables_overlap_weighting.R  balance tables before / after overlap weighting
│   ├── 12_baseline_tables_and_love_plots.R     PSM balance tables and Love plots
│   ├── 13_table1_overall.R                     Table 1
│   └── 14_biomarker_trajectories_matched_pairs.py  AFP / PIVKA-II trajectories within matched pairs
│
├── 02_subgroup_analysis/            overlap-weighted subgroup HRs, ΔRMST, balance
│   ├── 01_subgroup_overlap_weighting.R
│   ├── 02_subgroup_forest_plots.py
│   ├── 03_subgroup_balance_table.R
│   ├── 04_subgroup_balance_figure.py
│   └── 05_subgroup_rmst_matched.py
│
├── 03_treatment_timelines/          per-patient treatment courses
│   ├── 01_swimmer_plots.R
│   ├── 02_haic_to_antiangiogenic_interval.R
│   ├── 03_treatment_paths_after_haic_alone.py
│   └── 04_kaplan_meier_by_treatment_path.py
│
├── 04_rcs_interaction/              Stage 2a — restricted-cubic-spline biomarker × treatment interaction
│   ├── 01_prepare_pairwise_datasets.py         analysis datasets for route A (PSM, unweighted)
│   ├── 02_prepare_matched_datasets.py
│   ├── 03_extract_pre_immunotherapy_labs_matched.py
│   ├── 04_prepare_composite_datasets.py        analysis datasets for route B (composite, IPTW)
│   ├── 05_extract_pre_immunotherapy_labs_composite.py
│   ├── 06_plot_pre_immunotherapy_timing.py
│   ├── 07_rcs_interaction_matched.R            route A: single-biomarker curves
│   ├── 08_rcs_matrix_panel_matched.R           route A: 8 × 5 overview
│   ├── 09_rcs_interaction_composite_iptw.R     route B: single-biomarker curves (cut-point source)
│   ├── 10_rcs_matrix_panel_composite_iptw.R    route B: 8 × 5 overview
│   ├── 11_nlr_plr_independence.R
│   ├── 12_publication_panels_iptw.R            publication panels, route B (Fig. S5)
│   └── 13_publication_panels_psm.R             publication panels, route A
│
├── 05_interaction_forest/           Stage 2b — categorical interaction forest plots
│   ├── 01_forest_deferred_ici_matched.py            HAIC deferred ICI vs HAIC alone (PSM)
│   ├── 02_forest_deferred_ici_antiangiogenic_matched.py
│   ├── 03_forest_concurrent_ici_antiangiogenic_matched.py
│   ├── 04_forest_deferred_ici_iptw.py               same contrasts, IPTW on the full analysis set
│   ├── 05_forest_deferred_ici_antiangiogenic_iptw.py
│   └── 06_forest_concurrent_ici_antiangiogenic_iptw.py
│
├── 06_target_trial_emulation/       Stage 3 — clone-censor-weight target trial emulation (README inside)
│   ├── 01_tte_engine.R                        four emulations: eligibility, triggers, cloning, censoring,
│   │                                          time-varying IPCW, clustered Cox, RMST, bootstrap, sensitivities
│   ├── 02_tte_figures.py                      KM + ΔRMST panels (Fig. 5)
│   ├── 03_tte_pathway_classification.R        treatment-pathway classification for the adherence figures
│   ├── 04_tte_quality_figures.py              TARGET-aligned diagnostics (supplement Section 11)
│   ├── 05_tte_figures_thumbnail.py
│   ├── 06_derive_trigger_cutpoints.py         re-derives / asserts the trigger cut-points from the RCS fits
│   ├── 07_trigger_rule_schematic.py
│   └── sensitivity_no_psm/                    the same engine without the PSM-based eligibility pool
│
├── 07_external_benchmark/           independent-centre benchmark of the concurrent comparator
│   ├── 01_compare_survival.R
│   ├── 02_baseline_medians.R
│   └── 03_benchmark_figure.py
│
├── 08_figure_assembly/              assemble_figure2.py … assemble_figure7.py, build_figure_s1.py
├── 09_quality_control/              balance_and_overlap_report.py (SMD / ESS report for every weighting scheme)
└── docs/PIPELINE_STEPS.md           the 73 steps with commands and environment variables
```

---

## Methods at a glance

| Method | Where |
| --- | --- |
| 1:1 nearest-neighbour PSM (`MatchIt`, caliper 0.2) | `01_survival_comparison/01_propensity_score_matching.R` |
| CBPS-IPTW (`WeightIt`), stabilised and truncated | `01_survival_comparison/02_iptw_cbps_survival.R` |
| Overlap weighting (ATO) | `01_survival_comparison/07_overlap_weighting_pairwise.R`, `02_subgroup_analysis/` |
| RMST from weighted KM, bootstrap CIs | `01_survival_comparison/05_rmst_and_landmark.py` |
| RCS × treatment interaction (`rms::cph`, 3 knots, LR test, 200 bootstraps) | `04_rcs_interaction/` |
| Clone-censor-weight target trial emulation | `06_target_trial_emulation/01_tte_engine.R` |
| Stabilised IPCW: person-period pooled logistic model with cumulative weights (biomarker-guided arm); baseline logistic model for the day-14 censoring (early arm) | same |
| Weighted Cox on counting-process rows, `cluster = patient_id`, robust SE | same |
| 500-replicate patient-level bootstrap with weight re-estimation; E-value | same |
| Multiple imputation (`sklearn` IterativeImputer, random forest, seed 42) | applied when the analysis sets are built |

---

## Citation and license

Please cite the manuscript (see `CITATION.cff`). Code is released under the MIT License (`LICENSE`).

Corresponding author: Sun Yat-sen University Cancer Center, Department of Hepatobiliary Oncology.
For questions about the code, open an issue in this repository.
