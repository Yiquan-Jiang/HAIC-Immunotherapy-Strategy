# 06_target_trial_emulation — clone-censor-weight target trial emulation

```bash
Rscript 01_tte_engine.R                          # all four emulations (inputs: workspace/data/tidy_data)
TTE_ONLY=cohort_7group_psm02 Rscript 01_tte_engine.R
python3 02_tte_figures.py                        # KM + ΔRMST panels per cohort
Rscript 03_tte_pathway_classification.R          # pathway classification (needed by the quality figures)
python3 04_tte_quality_figures.py                # TARGET-aligned diagnostic figures
python3 06_derive_trigger_cutpoints.py           # re-derive the trigger cut-points and assert them
```

Outputs: `workspace/output/step3_tte/IT_RULES_R_cohorts/<cohort>[<TTE_OUT_SUFFIX>]/`.

## The four emulations

| Manuscript | Cohort key | Contrast | Eligible |
| --- | --- | --- | --- |
| A | `cohort_7group_psm02` | biomarker-guided deferred ICI vs early concurrent ICI | 481 |
| B | `cohort_3matched` | biomarker-guided deferred ICI + antiangiogenic vs early concurrent ICI + antiangiogenic | 1,589 |
| C | `cohort_deferredI_vs_deferredIT` | biomarker-guided deferred ICI vs biomarker-guided deferred ICI + antiangiogenic | 224 (112 matched pairs) |
| D | `cohort_adaptiveI_vs_triplet` | biomarker-guided deferred ICI vs early concurrent ICI + antiangiogenic | 1,485 |

Time zero is the first HAIC. Every eligible patient is cloned into both arms.

| | Early combination arm | Biomarker-guided arm |
| --- | --- | --- |
| Strategy | start the add-on within 14 days of the first HAIC | start the add-on only when a trigger fires, within 90 days of the trigger |
| Artificial censoring | at day 14 if the add-on has not started | at the deviation date: add-on without trigger, add-on before the trigger, no add-on within the grace window (Cohort C adds: add-on of the wrong type) |

Triggers are evaluated from the third HAIC cycle: insufficient decline from baseline of AFP, PIVKA-II or
PLR, or baseline extrahepatic / lymph-node metastasis; untriggered patients are re-checked after HAIC
(AFP > 20 ng/mL or PIVKA-II > 40 mAU/mL). Cut-points are the HR = 1.0 crossings of the route B RCS
curves (`04_rcs_interaction/09_rcs_interaction_composite_iptw.R`); `06_derive_trigger_cutpoints.py`
re-derives them and fails if the values in `CONFIGS` (top of the engine) drift.

## Estimation

- **Censoring weights.** Biomarker-guided arm: monthly person-period rows; pooled logistic model of
  "still uncensored in this interval" on time bins, baseline covariates, the AFP / PLR / PIVKA-II
  % changes known at the interval start (last observation carried forward), trigger status, cycles
  received and the ALBI score (Johnson formula from the latest albumin and total bilirubin; baseline ALBI
  until the first follow-up measurement); stabilised cumulative weights, 99th-percentile truncation within arm. Early arm (censoring
  only at day 14): a single logistic model on baseline covariates.
- **Hazard ratio.** Weighted Cox on `(start, stop]` counting-process rows with `cluster = patient_id`
  and robust standard errors; Schoenfeld test for proportional hazards; E-value.
- **RMST.** Weighted Kaplan–Meier (`survfit` on the same rows) at 6, 12, 24 and 36 months; 500-replicate
  patient-level bootstrap that re-estimates both arms' weights in every replicate.
- **Sensitivity analyses** (`R_Table4_sensitivity.csv`): weight truncation at the 95th / 99.5th percentile,
  unweighted, IPTW × IPCW, grace windows of 120 and 240 days; `TTE_IPCW_MINIMAL=1` reduced covariate
  set; `sensitivity_no_psm/` runs the same engine on the full strategy groups.

Switches: `TTE_IPCW_TV=0` selects the legacy clone-level censoring model (one row per clone, kept only
for comparison with the first release); `TTE_TV_KEEP_T0=1` keeps clones censored at time zero in the
censoring model as a first-interval censoring row; `TTE_N_BOOT` overrides the bootstrap size for smoke
tests; `TTE_OUT_SUFFIX` writes to a separate directory so existing results are never overwritten.

Do not edit the engine while an `Rscript` run is in progress: R reads the file incrementally.

## Output files per cohort

| File | Content |
| --- | --- |
| `R_main_results.csv` | HR, CI, P, E-value, clone counts, events, ESS, PH test |
| `R_Table3_RMST.csv` | RMST per arm, difference, bootstrap CI, bootstrap mean |
| `R_Table4_sensitivity.csv` | sensitivity analyses |
| `R_clone_dataset.csv`, `R_person_period.csv` | clone-level and interval-level weights |
| `R_IPCW_*.csv` | weight diagnostics (distribution, ESS over time, censoring curve, red flags, by time bin) |
| `R_trigger_table.csv`, `R_adherence_table.csv` | trigger day / stage per patient, adherence per clone |
| `km_dynamic.csv`, `km_early_combo.csv`, `R_risk_table.csv` | weighted survival curves and numbers at risk |
| `R_Fig1_KM_full.png`, `R_Fig2_forest.png` | panels assembled into the main figure |
| `eFig_Quality_*.png` | diagnostic figures (protocol table, CCW flow, balance, positivity, IPCW, PH, adherence, sensitivity landscape, follow-up, missingness) |
