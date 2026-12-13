# HAIC-Immunotherapy-Strategy

Analysis code for the manuscript

> *Deferred Immunotherapy Following Induction Arterial Chemotherapy for High-risk Unresectable Hepatocellular Carcinoma: A Biomarker-Guided Strategy from a 10-Year Real-World Cohort*

Sun Yat-sen University Cancer Center; patients treated from January 2019 to 2025.

---

## Treatment groups

| Group token (in data files) | Reader-facing name | N |
| --- | --- | --- |
| `HAIC_alone` | HAIC alone | 410 |
| `HAIC+I_concurrent` | HAIC concurrent ICI | 220 |
| `HAIC_then_I` | HAIC deferred ICI | 102 |
| `HAIC+T_concurrent` | HAIC concurrent antiangiogenic | 276 |
| `HAIC_then_T` | HAIC deferred antiangiogenic | 120 |
| `HAIC+I+T_concurrent` | HAIC concurrent ICI + antiangiogenic | 1,217 |
| `HAIC_then_I+T` | HAIC deferred ICI + antiangiogenic | 168 |
| `Systemic_I+T` | Systemic ICI + antiangiogenic (no HAIC) | 420 |

"Concurrent" = systemic therapy started within 14 days of the first HAIC; "deferred" = started
≥ 42 days after it. Names and colours come from one place: `common/group_names.*` and `common/palette.*`.

---

## Repository layout

```
HAIC-Immunotherapy-Strategy/
├── run_pipeline.py                  runs all 80 analysis steps in dependency order and checks their outputs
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
│   ├── 14_biomarker_trajectories_matched_pairs.py  AFP / PIVKA-II trajectories within matched pairs
│   ├── 15_rmst_bootstrap_ci.R                  bootstrap CIs for the CBPS-weighted RMST differences
│   └── 16_landmark_42_day_sensitivity.R        42-day landmark sensitivity (overlap weighting and PSM)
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
│   ├── 13_publication_panels_psm.R             publication panels, route A
│   └── 14_decision_date_matching.R             interaction with both groups measured on the same decision date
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
│   ├── 01_tte_engine.R                        Cohorts A, B, D: eligibility, triggers, cloning, censoring, day-0 and
│   │                                          time-varying weights, clustered Cox, RMST, bootstrap, sensitivities
│   ├── 02_tte_figures.py                      KM + ΔRMST panels
│   ├── 03_tte_cohort_c_first_ici.R            Cohort C: time zero = first ICI dose, antiangiogenic timing
│   ├── 04_tte_quality_figures.py              TARGET-aligned diagnostics (A, B, D)
│   ├── 05_tte_figures_thumbnail.py
│   ├── 06_derive_trigger_cutpoints.py         re-derives / asserts the trigger cut-points from the RCS fits
│   ├── 07_trigger_rule_schematic.py
│   ├── 08_tte_ph_panels.R                     data for the proportional-hazards diagnostics
│   ├── 09_tte_quality_figures_cohort_c.py     diagnostics for Cohort C
│   ├── 10_laboratory_safety.R                 grade ≥3 laboratory abnormalities and early death, same clones and weights
│   ├── 11_safety_figures.py
│   └── sensitivity_no_psm/                    earlier version without the PSM-based pool (kept for reference)
│
├── 07_external_benchmark/           independent-centre benchmark of the concurrent comparator
│   ├── 01_compare_survival.R
│   ├── 02_baseline_medians.R
│   └── 03_benchmark_figure.py
│
├── 08_figure_assembly/              assemble_figure2.py … assemble_figure7.py, build_figure_s1.py
├── 09_quality_control/              balance_and_overlap_report.py (SMD / ESS report for every weighting scheme)
└── docs/PIPELINE_STEPS.md           the 80 steps with commands and environment variables
```

---

## Methods at a glance

| Method | Where |
| --- | --- |
| 1:1 nearest-neighbour PSM (`MatchIt`, caliper 0.2) | `01_survival_comparison/01_propensity_score_matching.R` |
| CBPS-IPTW (`WeightIt`), stabilised and truncated | `01_survival_comparison/02_iptw_cbps_survival.R` |
| Overlap weighting (ATO) | `01_survival_comparison/07_overlap_weighting_pairwise.R`, `02_subgroup_analysis/` |
| RMST from weighted KM, bootstrap CIs | `01_survival_comparison/02_iptw_cbps_survival.R`, `15_rmst_bootstrap_ci.R` |
| 42-day landmark sensitivity | `01_survival_comparison/16_landmark_42_day_sensitivity.R` |
| RCS × treatment interaction (`rms::cph`, 3 knots, LR test, 200 bootstraps) | `04_rcs_interaction/` |
| Decision-date matching: each patient starting deferred ICI-based therapy vs. up to four patients alive and untreated on that day, exact on HAIC cycles, calipers on the propensity score and the biomarker change; weighted Cox from that day, patient-clustered variance | `04_rcs_interaction/14_decision_date_matching.R` |
| Clone-censor-weight target trial emulation | `06_target_trial_emulation/01_tte_engine.R`, `03_tte_cohort_c_first_ici.R` |
| Day-0 weight for clones that deviate on the day of time zero: per arm, logistic model over all eligible patients, stabilised, multiplied into the censoring weights | `06_target_trial_emulation/01_tte_engine.R` |
| Stabilised time-varying IPCW: monthly person-period pooled logistic model on baseline covariates and time-updated AFP / PIVKA-II / PLR changes, trigger status, HAIC cycles and ALBI score, and calendar year, with cumulative weights (biomarker-guided arm); baseline logistic model for the day-14 censoring (early arm) | same |
| Weighted Cox on counting-process rows, `cluster = patient_id`, robust SE | same |
| 500-replicate patient-level bootstrap with weight re-estimation; E-value | same |
| Laboratory safety: weighted Aalen–Johansen cumulative incidence, death as competing event | `06_target_trial_emulation/10_laboratory_safety.R` |
| Multiple imputation (`sklearn` IterativeImputer, random forest, seed 42) | applied when the analysis sets are built |

---

## Citation and license

Please cite the manuscript (see `CITATION.cff`). Code is released under the MIT License (`LICENSE`).

Corresponding author: Sun Yat-sen University Cancer Center, Department of Hepatobiliary Oncology.
For questions about the code, open an issue in this repository.
