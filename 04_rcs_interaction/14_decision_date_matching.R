#!/usr/bin/env Rscript
# 14_decision_date_matching.R
#
# Biomarker x treatment interaction for adding ICI-based therapy after induction HAIC, with both
# groups measured at the same decision date (design and inputs: decision_date_functions.R).
#
#   exact matching   number of HAIC cycles before the decision date; alive and untreated on that date
#   calipers         propensity score (overlap-weighting covariates + marker) and the marker itself
#   ratio            up to 1:4, controls weighted 1/k
#   outcome          OS from the decision date; controls censored when they start systemic therapy
#   model            weighted Cox, adjusted for ALBI and neutrophils on the decision date,
#                    stratified by regimen, robust variance clustered by patient
#
# Outputs (output/step1_rcs_interaction/decision_date_matching/):
#   decision_date_results.csv      every marker x state (change, decision-date value, baseline)
#   decision_date_sensitivity.csv  AFP, PIVKA-II and PLR change under alternative specifications
#   decision_date_balance.csv      standardized mean differences after matching

args_all <- commandArgs(trailingOnly = FALSE)
fa <- args_all[grepl("^--file=", args_all)]
SCRIPT_DIR <- if (length(fa)) dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/")) else getwd()
.COMMON_DIR <- normalizePath(file.path(SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))
source(file.path(SCRIPT_DIR, "decision_date_functions.R"))

OUT <- file.path(OUTPUT_DIR, "step1_rcs_interaction", "decision_date_matching")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

x <- load_all()
covs <- names(x$covariates)
ok <- x$p$start <= HORIZON_DAYS & x$p$os_days > x$p$start & x$p$main_group %in% c("HAIC_then_I", "HAIC_then_I+T")
d <- build_risk_sets(x$p, x$labs, x$haic, x$baseline, x$covariates, x$p$patient_id[ok])
cat("started deferred ICI-based therapy:", sum(ok), "| candidate rows:", nrow(d), "\n")

results <- NULL; bal <- NULL
for (state in c("change", "decision", "baseline")) for (m in names(MARKERS)) {
  r <- analyse_marker(d, m, state, covs)
  results <- rbind(results, data.frame(state = state, marker = m, t(r$row)))
  bal <- rbind(bal, data.frame(state = state, marker = m, covariate = names(r$balance), smd = unname(r$balance)))
}
# Benjamini-Hochberg within each state
results$interaction_q <- ave(results$interaction_per_sd_p, results$state, FUN = function(p) p.adjust(p, "BH"))
write.csv(results, file.path(OUT, "decision_date_results.csv"), row.names = FALSE)
write.csv(bal, file.path(OUT, "decision_date_balance.csv"), row.names = FALSE)

specs <- list(
  primary = list(), ratio_1_2 = list(ratio = 2), ratio_1_1 = list(ratio = 1), cutpoint_50 = list(cutpoint = -50),
  ici_only = list(keep = d$regimen == "ICI"), ici_antiangiogenic_only = list(keep = d$regimen == "ICI_AAT"),
  from_2019 = list(keep = d$year >= 2019), start_within_180_days = list(keep = d$day <= 180))
sens <- NULL
for (m in names(CUTPOINTS)) for (s in names(specs)) {
  a <- specs[[s]]
  z <- if (is.null(a$keep)) d else d[a$keep, ]
  r <- analyse_marker(z, m, "change", covs, ratio = if (is.null(a$ratio)) 4 else a$ratio, cutpoint = a$cutpoint)
  sens <- rbind(sens, data.frame(marker = m, specification = s, t(r$row)))
}
write.csv(sens, file.path(OUT, "decision_date_sensitivity.csv"), row.names = FALSE)

print(results[, c("state", "marker", "treated", "treated_deaths", "above_hr", "below_hr", "interaction_per_sd_hr",
                  "interaction_per_sd_p", "interaction_q")], digits = 3, row.names = FALSE)
