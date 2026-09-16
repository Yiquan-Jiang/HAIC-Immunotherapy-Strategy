# sensitivity_no_psm — the same emulation without the PSM-based eligibility pool

**Sensitivity analysis, not the primary result.**

`01_tte_engine_no_psm.R` is `../01_tte_engine.R` with one change: eligibility is not the union of
propensity-score-matched pairs and the concurrent arm, but the full strategy groups read directly from
`main_group` (HAIC alone ∪ HAIC deferred X ∪ HAIC concurrent X). Trigger rules, censoring, the
time-varying IPCW, the clustered Cox model, RMST and the sensitivity analyses are identical, so the
difference in hazard ratios isolates the effect of the eligibility pool.

| Cohort key (no PSM) | Primary counterpart | Composition |
| --- | --- | --- |
| `cohort_full_HthenI_vs_HIconc` | `cohort_7group_psm02` | HAIC alone + HAIC deferred ICI + HAIC concurrent ICI |
| `cohort_full_HthenIT_vs_HITconc` | `cohort_3matched` | HAIC alone + HAIC deferred ICI + antiangiogenic + HAIC concurrent ICI + antiangiogenic |
| `cohort_full_HthenI_vs_HITconc` | `cohort_adaptiveI_vs_triplet` | HAIC alone + HAIC deferred ICI + HAIC concurrent ICI + antiangiogenic |

```bash
Rscript 01_tte_engine_no_psm.R                       # inputs: workspace/data/tidy_data
python3 02_tte_figures_no_psm.py
Rscript 03_tte_pathway_classification_no_psm.R
python3 04_tte_quality_figures_no_psm.py
Rscript 05_tte_flow_diagram_no_psm.R                 # draw.io flow diagram of cloning and censoring
```

Outputs: `workspace/output/step3_tte/IT_RULES_R_cohorts_no_psm/<cohort>/` (same file set as the primary engine).
