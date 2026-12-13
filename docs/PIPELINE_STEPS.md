# Pipeline steps (`run_pipeline.py`)

`python3 run_pipeline.py [group ...]` runs the steps below in order. Each step must produce the artefacts listed in its `expect` field or the run fails.

| # | Group | Step | Command | Environment |
|---|---|---|---|---|
| | **stage1** | *Stage 1: pairwise PSM, CBPS-IPTW, KM / RMST / landmark, overlap-weighted forest and KM, 42-day landmark sensitivity, baseline tables, Table 1, biomarker trajectories within matched pairs* | | |
| 1 | stage1 | step3_psm | `Rscript 01_survival_comparison/01_propensity_score_matching.R` | `EIGHT_GROUP=1` |
| 2 | stage1 | step3b_iptw | `Rscript 01_survival_comparison/02_iptw_cbps_survival.R` | `EIGHT_GROUP=1` |
| 3 | stage1 | rmst_bootstrap_ci | `Rscript 01_survival_comparison/15_rmst_bootstrap_ci.R` | `EIGHT_GROUP=1`; `RMST_BOOT_B` (1000), `RMST_BOOT_CORES` optional |
| 4 | stage1 | step4_km | `python3 01_survival_comparison/03_kaplan_meier_curves.py` | `EIGHT_GROUP=1` |
| 5 | stage1 | step4b_km_template | `python3 01_survival_comparison/04_kaplan_meier_matched_pairs.py` | `EIGHT_GROUP=1` |
| 6 | stage1 | step4c_rmst | `python3 01_survival_comparison/05_rmst_and_landmark.py` | `EIGHT_GROUP=1` |
| 7 | stage1 | step5d_forest_sysit | `python3 01_survival_comparison/06_forest_vs_systemic_therapy.py` | `EIGHT_GROUP=1` |
| 8 | stage1 | step5e_ow_vs_haic | `Rscript 01_survival_comparison/07_overlap_weighting_pairwise.R` |  |
| 9 | stage1 | step5e_ow_vs_sysit | `Rscript 01_survival_comparison/07_overlap_weighting_pairwise.R` | `OW_REF=Systemic_I+T` |
| 10 | stage1 | landmark_42_day | `Rscript 01_survival_comparison/16_landmark_42_day_sensitivity.R` |  |
| 11 | stage1 | step5f_forest_ow | `python3 01_survival_comparison/08_forest_overlap_weighting.py` | `EIGHT_GROUP=1` |
| 12 | stage1 | step5g_km_ow | `python3 01_survival_comparison/10_kaplan_meier_overlap_weighting.py` | `EIGHT_GROUP=1` |
| 13 | stage1 | step5h_baseline_ow | `Rscript 01_survival_comparison/11_baseline_tables_overlap_weighting.R` | `EIGHT_GROUP=1` |
| 14 | stage1 | step6_tables_love | `Rscript 01_survival_comparison/12_baseline_tables_and_love_plots.R` | `EIGHT_GROUP=1` |
| 15 | stage1 | step6b_table1 | `Rscript 01_survival_comparison/13_table1_overall.R` | `EIGHT_GROUP=1` |
| 16 | stage1 | psm_afp_pivka_dyn | `python3 01_survival_comparison/14_biomarker_trajectories_matched_pairs.py` | `EIGHT_GROUP=1` |
| | **subgroup** | *Overlap-weighted subgroup analyses (HR, ΔRMST, balance)* | | |
| 17 | subgroup | step7_subgroup_ow | `Rscript 02_subgroup_analysis/01_subgroup_overlap_weighting.R` | `EIGHT_GROUP=1` |
| 18 | subgroup | step7_subgroup_plots | `python3 02_subgroup_analysis/02_subgroup_forest_plots.py` | `EIGHT_GROUP=1` |
| 19 | subgroup | step7_ow_bal_table | `Rscript 02_subgroup_analysis/03_subgroup_balance_table.R` | `EIGHT_GROUP=1` |
| 20 | subgroup | step7_ow_bal_figure | `python3 02_subgroup_analysis/04_subgroup_balance_figure.py` | `EIGHT_GROUP=1` |
| 21 | subgroup | step7_subgroup_psm | `python3 02_subgroup_analysis/05_subgroup_rmst_matched.py` | `EIGHT_GROUP=1` |
| | **rcs** | *Stage 2a: restricted-cubic-spline biomarker × treatment interaction (route A PSM, route B composite IPTW), pre-immunotherapy lab extraction, publication panels* | | |
| 22 | rcs | rcs_prepare_pairs | `python3 04_rcs_interaction/01_prepare_pairwise_datasets.py` |  |
| 23 | rcs | rcs_prepare_matched | `python3 04_rcs_interaction/02_prepare_matched_datasets.py` |  |
| 24 | rcs | rcs_extract_preit | `python3 04_rcs_interaction/03_extract_pre_immunotherapy_labs_matched.py` |  |
| 25 | rcs | rcs_prepare_composite | `python3 04_rcs_interaction/04_prepare_composite_datasets.py` |  |
| 26 | rcs | rcs_composite_labs | `python3 04_rcs_interaction/05_extract_pre_immunotherapy_labs_composite.py` |  |
| 27 | rcs | rcs_preit_timing | `python3 04_rcs_interaction/06_plot_pre_immunotherapy_timing.py` |  |
| 28 | rcs | rcs_dual_timescale | `Rscript 04_rcs_interaction/07_rcs_interaction_matched.R` |  |
| 29 | rcs | rcs_matrix_panel | `Rscript 04_rcs_interaction/08_rcs_matrix_panel_matched.R` |  |
| 30 | rcs | rcs_composite_THEN_IT | `Rscript 04_rcs_interaction/09_rcs_interaction_composite_iptw.R` | `AFP_PIVKA_COHORT=THEN_IT` |
| 31 | rcs | rcs_composite_THEN_I | `Rscript 04_rcs_interaction/09_rcs_interaction_composite_iptw.R` | `AFP_PIVKA_COHORT=THEN_I` |
| 32 | rcs | rcs_composite_THEN_T | `Rscript 04_rcs_interaction/09_rcs_interaction_composite_iptw.R` | `AFP_PIVKA_COHORT=THEN_T` |
| 33 | rcs | rcs_composite_T_CONC | `Rscript 04_rcs_interaction/09_rcs_interaction_composite_iptw.R` | `AFP_PIVKA_COHORT=T_CONC` |
| 34 | rcs | rcs_composite_I_CONC | `Rscript 04_rcs_interaction/09_rcs_interaction_composite_iptw.R` | `AFP_PIVKA_COHORT=I_CONC` |
| 35 | rcs | rcs_composite_IT_CONC | `Rscript 04_rcs_interaction/09_rcs_interaction_composite_iptw.R` | `AFP_PIVKA_COHORT=IT_CONC` |
| 36 | rcs | rcs_matrix_THEN_IT | `Rscript 04_rcs_interaction/10_rcs_matrix_panel_composite_iptw.R` | `AFP_PIVKA_COHORT=THEN_IT` |
| 37 | rcs | rcs_matrix_THEN_I | `Rscript 04_rcs_interaction/10_rcs_matrix_panel_composite_iptw.R` | `AFP_PIVKA_COHORT=THEN_I` |
| 38 | rcs | rcs_matrix_THEN_T | `Rscript 04_rcs_interaction/10_rcs_matrix_panel_composite_iptw.R` | `AFP_PIVKA_COHORT=THEN_T` |
| 39 | rcs | rcs_matrix_T_CONC | `Rscript 04_rcs_interaction/10_rcs_matrix_panel_composite_iptw.R` | `AFP_PIVKA_COHORT=T_CONC` |
| 40 | rcs | rcs_matrix_I_CONC | `Rscript 04_rcs_interaction/10_rcs_matrix_panel_composite_iptw.R` | `AFP_PIVKA_COHORT=I_CONC` |
| 41 | rcs | rcs_matrix_IT_CONC | `Rscript 04_rcs_interaction/10_rcs_matrix_panel_composite_iptw.R` | `AFP_PIVKA_COHORT=IT_CONC` |
| 42 | rcs | rcs_nlr_plr_indep | `Rscript 04_rcs_interaction/11_nlr_plr_independence.R` |  |
| 43 | rcs | rcs_pubfig_iptw | `Rscript 04_rcs_interaction/12_publication_panels_iptw.R` |  |
| 44 | rcs | rcs_pubfig_psm | `Rscript 04_rcs_interaction/13_publication_panels_psm.R` |  |
| 45 | rcs | decision_date_matching | `Rscript 04_rcs_interaction/14_decision_date_matching.R` |  |
| | **tte** | *Stage 3: target trial emulations (clone-censor-weight; day-0 and time-varying censoring weights), reduced-covariate sensitivity, figures, quality diagnostics, laboratory safety* | | |
| 46 | tte | tte_cohorts | `Rscript 06_target_trial_emulation/01_tte_engine.R <workspace>/data/tidy_data` | `TTE_N_BOOT` (500) and design switches optional, see the README there |
| 47 | tte | tte_cohort_c | `Rscript 06_target_trial_emulation/03_tte_cohort_c_first_ici.R` | `TTE_N_BOOT` (500) optional |
| 48 | tte | tte_sens_ipcwmin | `Rscript 06_target_trial_emulation/01_tte_engine.R <workspace>/data/tidy_data` | `TTE_IPCW_MINIMAL=1`, `TTE_OUT_SUFFIX=_ipcwmin` |
| 49 | tte | tte_figures | `python3 06_target_trial_emulation/02_tte_figures.py` |  |
| 50 | tte | tte_ph_panels | `Rscript 06_target_trial_emulation/08_tte_ph_panels.R` |  |
| 51 | tte | tte_quality | `python3 06_target_trial_emulation/04_tte_quality_figures.py` |  |
| 52 | tte | tte_quality_cohort_c | `python3 06_target_trial_emulation/09_tte_quality_figures_cohort_c.py` |  |
| 53 | tte | tte_safety | `Rscript 06_target_trial_emulation/10_laboratory_safety.R` | `TOX_N_BOOT` (500) optional |
| 54 | tte | tte_safety_figures | `python3 06_target_trial_emulation/11_safety_figures.py` |  |
| | **tte_nopsm** | *Stage 3, earlier version without the PSM-based pool (kept for reference; no day-0 weights)* | | |
| 55 | tte_nopsm | nopsm_cohorts | `Rscript 06_target_trial_emulation/sensitivity_no_psm/01_tte_engine_no_psm.R <workspace>/data/tidy_data` |  |
| 56 | tte_nopsm | nopsm_pathway | `Rscript 06_target_trial_emulation/sensitivity_no_psm/03_tte_pathway_classification_no_psm.R <workspace>` |  |
| 57 | tte_nopsm | nopsm_figures | `python3 06_target_trial_emulation/sensitivity_no_psm/02_tte_figures_no_psm.py` |  |
| 58 | tte_nopsm | nopsm_quality | `python3 06_target_trial_emulation/sensitivity_no_psm/04_tte_quality_figures_no_psm.py` |  |
| | **forest** | *Stage 2b: categorical interaction forest plots* | | |
| 59 | forest | pubfig_01_0 | `python3 05_interaction_forest/01_forest_deferred_ici_matched.py` |  |
| 60 | forest | pubfig_02_1 | `python3 05_interaction_forest/02_forest_deferred_ici_antiangiogenic_matched.py` |  |
| 61 | forest | pubfig_03_2 | `python3 05_interaction_forest/03_forest_concurrent_ici_antiangiogenic_matched.py` |  |
| 62 | forest | pubfig_04_3 | `python3 05_interaction_forest/04_forest_deferred_ici_iptw.py` |  |
| 63 | forest | pubfig_05_4 | `python3 05_interaction_forest/05_forest_deferred_ici_antiangiogenic_iptw.py` |  |
| 64 | forest | pubfig_06_5 | `python3 05_interaction_forest/06_forest_concurrent_ici_antiangiogenic_iptw.py` |  |
| | **ext** | *External-centre benchmark of the concurrent ICI + antiangiogenic comparator* | | |
| 65 | ext | ext_compare | `Rscript 07_external_benchmark/01_compare_survival.R` |  |
| 66 | ext | ext_baseline_medians | `Rscript 07_external_benchmark/02_baseline_medians.R` |  |
| 67 | ext | ext_figure | `python3 07_external_benchmark/03_benchmark_figure.py` |  |
| | **misc** | *Swimmer plots, HAIC-to-antiangiogenic interval, treatment paths after HAIC alone* | | |
| 68 | misc | swimmer | `Rscript 03_treatment_timelines/01_swimmer_plots.R` | `EIGHT_GROUP=1`, `SWIM_NO_BOTTOM_LEGEND=1` |
| 69 | misc | haic_to_target | `Rscript 03_treatment_timelines/02_haic_to_antiangiogenic_interval.R` |  |
| 70 | misc | treatment_paths | `python3 03_treatment_timelines/03_treatment_paths_after_haic_alone.py` | `EIGHT_GROUP=1` |
| 71 | misc | km_by_treatment_path | `python3 03_treatment_timelines/04_kaplan_meier_by_treatment_path.py` | `EIGHT_GROUP=1` |
| | **figs** | *Assembly of main Figures 2–7 and Figure S1 from panel outputs* | | |
| 72 | figs | assemble_fig2 | `python3 08_figure_assembly/assemble_figure2.py` |  |
| 73 | figs | assemble_fig3 | `python3 08_figure_assembly/assemble_figure3.py` |  |
| 74 | figs | assemble_fig4 | `python3 08_figure_assembly/assemble_figure4.py` |  |
| 75 | figs | assemble_fig5 | `python3 08_figure_assembly/assemble_figure5.py` |  |
| 76 | figs | assemble_fig6 | `python3 08_figure_assembly/assemble_figure6.py` |  |
| 77 | figs | assemble_fig7 | `python3 08_figure_assembly/assemble_figure7.py` |  |
| 78 | figs | build_figS1 | `python3 08_figure_assembly/build_figure_s1.py` |  |
| | **qc** | *Balance / overlap report and trigger cut-point assertion* | | |
| 79 | qc | check_qc | `python3 09_quality_control/balance_and_overlap_report.py` |  |
| 80 | qc | derive_tte_cutpoints | `python3 06_target_trial_emulation/06_derive_trigger_cutpoints.py` |  |

Total: 80 steps.
