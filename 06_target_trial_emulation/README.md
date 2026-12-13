# 06_target_trial_emulation — clone-censor-weight target trial emulation

```bash
Rscript 01_tte_engine.R                  # Cohorts A, B, D (inputs: workspace/data/tidy_data)
Rscript 03_tte_cohort_c_first_ici.R      # Cohort C (also needs data/labs_long.csv, data/treatments_long.csv)
python3 02_tte_figures.py                # KM + ΔRMST panels per cohort
Rscript 08_tte_ph_panels.R               # data for the proportional-hazards figure
python3 04_tte_quality_figures.py        # TARGET-aligned diagnostic figures, Cohorts A, B, D
python3 09_tte_quality_figures_cohort_c.py
Rscript 10_laboratory_safety.R           # grade ≥3 laboratory abnormalities, early death, HAIC delivery
python3 11_safety_figures.py
python3 06_derive_trigger_cutpoints.py   # re-derive the trigger cut-points and assert them
```

Outputs: `workspace/output/step3_tte/IT_RULES_R_cohorts/<cohort>[<TTE_OUT_SUFFIX>]/`, `cohortC_ici_t0/` and
`laboratory_safety/`.

## The four emulations

| Manuscript | Cohort key | Contrast | Eligible |
| --- | --- | --- | --- |
| A | `cohort_7group_psm02` | biomarker-guided deferred ICI vs early concurrent ICI | 2,599 |
| B | `cohort_3matched` | biomarker-guided deferred ICI + antiangiogenic vs early concurrent ICI + antiangiogenic | 2,656 |
| C | `cohort_C_ici_t0` | antiangiogenic therapy deferred vs started within 30 days of the first ICI dose | 331 |
| D | `cohort_adaptiveI_vs_triplet` | biomarker-guided deferred ICI vs early concurrent ICI + antiangiogenic | 2,599 |

In A, B and D time zero is the first HAIC (from January 2019) and every patient of the study cohort is eligible,
whatever was given later; patients listed in the optional `data/tte_exclude_ids.csv` are left out. In A and D the type
of add-on counts: an antiangiogenic agent within 30 days of ICI is a deviation from "ICI alone", its absence a deviation
from "ICI + antiangiogenic". In C time zero is the first ICI dose after induction HAIC. Every eligible patient is cloned
into both arms. (The cohort keys are historical; no matching is involved.)

| A, B, D | Early combination arm | Biomarker-guided arm |
| --- | --- | --- |
| Strategy | start the add-on within 14 days of the first HAIC | start the add-on only when a trigger fires, within 90 days of the trigger |
| Artificial censoring | on day 14 if the add-on has not started; on the day an add-on of the wrong type starts | at the deviation date: add-on without trigger, add-on before the trigger, no add-on within the grace window, add-on of the wrong type |

Triggers are evaluated from the third HAIC cycle: insufficient decline from baseline of AFP, PIVKA-II or
PLR, or baseline extrahepatic / lymph-node metastasis; untriggered patients are re-checked after HAIC
(AFP > 20 ng/mL or PIVKA-II > 40 mAU/mL). Cut-points are the HR = 1.0 crossings of the route B RCS
curves (`04_rcs_interaction/09_rcs_interaction_composite_iptw.R`); `06_derive_trigger_cutpoints.py`
re-derives them and fails if the values in `CONFIGS` (top of the engine) drift.

## Estimation

- **Day-0 weights.** Many clones deviate on day 0 itself, for example every patient given ICI with the first HAIC in the
  biomarker-guided arm. They are censored at time zero and contribute no follow-up, so the monthly censoring model never
  sees them. For each arm a logistic model over all eligible patients (baseline covariates, calendar year) gives the
  probability of still following the strategy after day 0; the stabilised inverse is multiplied into the censoring
  weights. Without it the two arms are compared in differently selected patients. An arm without day-0 deviations has
  weight 1. `TTE_DAY0_WEIGHTS=0` switches it off.
- **Censoring weights.** Biomarker-guided arm: monthly person-period rows; pooled logistic model of
  "still uncensored in this interval" on time bins, baseline covariates, calendar year, the AFP / PLR / PIVKA-II
  % changes known at the interval start (last observation carried forward), trigger status, cycles
  received and the ALBI score (Johnson formula from the latest albumin and total bilirubin; baseline ALBI
  until the first follow-up measurement); stabilised cumulative weights. Early arm of B (censoring only on day 14): a
  single logistic model on baseline covariates and calendar year; early arms of A and D, where a clone can also deviate
  by add-on type: the pooled model. The product of both weights is truncated at the 99th percentile within arm.
- **Cohort C.** Covariates at the first ICI dose (baseline tumour burden; AFP, PIVKA-II, ALBI, platelets and NLR in the
  30 days before; HAIC cycles and days since the first HAIC; calendar year). Its discrete-time model starts on day 0,
  so it needs no separate day-0 weight.
- **Hazard ratio.** Weighted Cox on `(start, stop]` counting-process rows with `cluster = patient_id`
  and robust standard errors; Schoenfeld test for proportional hazards; E-value.
- **RMST.** Weighted Kaplan–Meier (`survfit` on the same rows) at 6, 12, 24 and 36 months; 500-replicate
  patient-level bootstrap that re-estimates both arms' weights in every replicate.
- **Sensitivity analyses** (`R_Table4_sensitivity.csv`): weight truncation at the 95th / 99.5th percentile,
  unweighted, IPTW × IPCW, grace windows of 120 and 240 days; `TTE_IPCW_MINIMAL=1` reduced covariate set.
- **Laboratory safety.** Same clones, follow-up and weights; weighted Aalen–Johansen cumulative incidence of the first
  grade ≥3 abnormality with death as competing event, by day 90 and 180; death by day 90 and 180; the bootstrap
  re-estimates both weights.

| Switch | Default | Effect |
| --- | --- | --- |
| `TTE_DAY0_WEIGHTS` | `1` | day-0 weights |
| `TTE_IPCW_TV` | `1` | time-varying censoring model; `0` = one row per clone, as in the first release |
| `TTE_IPCW_YEAR` | `1` | calendar year in the day-0 and censoring models |
| `TTE_FULL_POOL` | `1` | all patients of the study cohort; `0` = the matched pairs used in earlier versions |
| `TTE_POOL_FROM` | `2019-01-01` | earliest first HAIC; `none` = no limit |
| `TTE_STRICT_TYPE` | `1` | add-on type counts in A and D |
| `TTE_ONLY` | A, B, D | comma-separated cohort keys |
| `TTE_N_BOOT` | `500` | bootstrap replicates (also read by script 03) |
| `TTE_OUT_SUFFIX` | none | separate output directory, so existing results are not overwritten |

`sensitivity_no_psm/` holds an earlier version of the analysis (full strategy groups, no day-0 weights), kept for
reference.

Do not edit the engine while an `Rscript` run is in progress: R reads the file incrementally.

## Output files per cohort

| File | Content |
| --- | --- |
| `R_main_results.csv` | HR, CI, P, E-value, clone counts, events, ESS, PH test |
| `R_Table3_RMST.csv` | RMST per arm, difference, bootstrap CI, bootstrap mean |
| `R_Table4_sensitivity.csv` | sensitivity analyses |
| `R_clone_dataset.csv`, `R_person_period.csv` | clone-level and interval-level weights |
| `R_IPCW_*.csv` | weight diagnostics (distribution, ESS over time, censoring curve, red flags, by time bin) |
| `tv_pp_full.rds` | person-period data and weight functions for the safety bootstrap |
| `R_trigger_table.csv`, `R_adherence_table.csv` | trigger day / stage per patient, adherence per clone |
| `km_dynamic.csv`, `km_early_combo.csv`, `R_risk_table.csv` | weighted survival curves and numbers at risk |
| `R_Fig1_KM_full.png`, `R_Fig2_forest.png` | panels assembled into the main figure |
| `eFig_Quality_*.png` | diagnostic figures (protocol table, CCW flow, balance, positivity, IPCW, PH, adherence, sensitivity landscape, follow-up) |
