#!/usr/bin/env Rscript
# 16_landmark_42_day_sensitivity.R — 42-day landmark sensitivity of the two adjusted analyses
#
# Deferred groups had to survive until their systemic therapy started (>= 42 days after the first HAIC) to be classified;
# concurrent and HAIC-alone patients did not. Here the time origin moves to day 42.
#   OW  : patients alive and in follow-up at day 42; PS, overlap weights, balance and the robust weighted Cox model are
#         re-estimated in that population (covariates of 07_overlap_weighting_pairwise.R).
#   PSM : pairs of the primary analysis; a pair is dropped when either member died or was censored by day 42; unadjusted
#         Cox model and log-rank test as in the matched Kaplan-Meier figure.
# Every primary estimate is first reproduced from the same code path (asserted). Also reports the days from the first
# HAIC to the first systemic dose in the deferred groups, i.e. the immortal time that remains beyond day 42.
# Needs the outputs of 01_propensity_score_matching.R and 07_overlap_weighting_pairwise.R.
# Output: results/landmark42/{ow_landmark42.csv, psm_landmark42.csv, deferral_days.csv}

suppressMessages({
  library(dplyr); library(readr); library(WeightIt); library(cobalt); library(survival)
})
.SCRIPT_DIR <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(gsub("~\\+~", " ", f[1]))) else getwd()
})
.COMMON_DIR <- normalizePath(file.path(.SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))  # workspace layout (see common/paths.R)
BASE_DIR <- WORKSPACE
RES <- file.path(BASE_DIR, "results"); OUT <- file.path(RES, "landmark42")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LM <- 42 / 30.44
raw <- read_csv(file.path(BASE_DIR, "data", "analysis_ready_8group.csv"), show_col_types = FALSE)
cat(sprintf("N = %d\n", nrow(raw)))

# ---------------------------------------------------------------- OW (data preparation of script 07)
prep <- raw %>%
  mutate(
    death = if_else(death_status %in% c("Yes","1","TRUE","yes"), 1L, 0L),
    afp_cat = factor(case_when(afp < 20 ~ 0L, afp < 400 ~ 1L, TRUE ~ 2L)),
    pivka_log = log10(pmax(pivka, 0.01) + 1),
    tbil_log  = log10(pmax(tbil,  0.01) + 1),
    tumor_gt10cm   = if_else(tumor_max_diameter_cm > 10, 1L, 0L),
    tumor_multiple = if_else(tumor_count_category == ">3", 1L, 0L),
    pvtt_grade_cat = factor(case_when(
      pvtt_classification == "Absent" ~ 0L, pvtt_classification == "Vp1/2" ~ 1L,
      pvtt_classification == "Vp3/4"  ~ 2L, TRUE ~ 0L)),
    hvtt_present     = if_else(hvtt == "Yes", 1L, 0L),
    ivc_ra_present   = if_else(ivc_or_ra_thrombus == "Yes", 1L, 0L),
    distant_meta_bin = if_else(distant_metastasis == "Yes", 1L, 0L),
    lymph_meta_bin   = if_else(lymph_node_metastasis == "Yes", 1L, 0L),
    ascites_bin      = if_else(ascites != "Absent", 1L, 0L),
    albi_23_fac      = factor(if_else(as.integer(albi_grade) >= 2L, 1L, 0L)),
    varices_bin      = if_else(varices == "Yes", 1L, 0L)
  ) %>%
  filter(!is.na(os_months), os_months > 0, !is.na(death))
COVS <- c("afp_cat","pivka_log","tumor_gt10cm","tumor_multiple","pvtt_grade_cat",
          "hvtt_present","ivc_ra_present","distant_meta_bin","lymph_meta_bin",
          "ascites_bin","albi_23_fac","tbil_log","alb","plt","age",
          "tumor_max_diameter_cm","nlr","varices_bin")
fml <- as.formula(paste("treat ~", paste(COVS, collapse = " + ")))
REF <- "HAIC_alone"
ROWS <- c("HAIC+I_concurrent", "HAIC_then_I", "HAIC+T_concurrent", "HAIC_then_T",
          "HAIC+I+T_concurrent", "HAIC_then_I+T", "Systemic_I+T")
ow_primary <- read_csv(file.path(RES, "ow_vs_haic_alone_8group", "ow_forest_data.csv"), show_col_types = FALSE)
ess <- function(w) sum(w)^2 / sum(w^2)

ow_fit <- function(d) {
  d <- d %>% filter(if_all(all_of(COVS), ~ !is.na(.)))
  W <- weightit(fml, data = d, method = "glm", estimand = "ATO")
  d$ow <- W$weights
  bt <- bal.tab(W, un = TRUE, stats = "mean.diffs", binary = "std", continuous = "std")$Balance
  s <- summary(coxph(Surv(time, death) ~ treat, data = d, weights = ow, robust = TRUE))
  data.frame(n_row = sum(d$treat == 1), n_ref = sum(d$treat == 0),
             ess_row = ess(d$ow[d$treat == 1]), ess_ref = ess(d$ow[d$treat == 0]),
             max_smd = max(abs(bt$Diff.Adj), na.rm = TRUE),
             HR = s$conf.int[1, 1], lo = s$conf.int[1, 3], hi = s$conf.int[1, 4], p = s$coefficients[1, "Pr(>|z|)"])
}
ow_rows <- list()
for (g in ROWS) {
  d <- prep %>% filter(main_group %in% c(REF, g)) %>% mutate(treat = as.integer(main_group == g))
  pr <- ow_fit(d %>% mutate(time = os_months))
  ref <- ow_primary %>% filter(group == g)
  stopifnot(abs(pr$HR - ref$HR) < 1e-3, abs(pr$lo - ref$CI_lower) < 1e-3)
  lmk <- ow_fit(d %>% filter(os_months > LM) %>% mutate(time = os_months - LM))
  ow_rows[[g]] <- bind_rows(cbind(group = g, analysis = "primary", pr), cbind(group = g, analysis = "landmark42", lmk))
}
ow_out <- bind_rows(ow_rows)
write_csv(ow_out, file.path(OUT, "ow_landmark42.csv"))
cat("\nOW vs HAIC alone: primary vs 42-day landmark\n"); print(ow_out %>% mutate(across(where(is.numeric), ~ round(., 3))))

# ---------------------------------------------------------------- PSM
PSM <- file.path(RES, "psm_balance_tables_complete_8group")
ad <- read_csv(file.path(BASE_DIR, "data", "analysis_ready_8group.csv"), show_col_types = FALSE) %>%
  transmute(patient_id, os_months, death = as.integer(death_status %in% c("Yes", "1", "TRUE", "yes")))
fin <- read_csv(file.path(PSM, "survival_analysis_final.csv"), show_col_types = FALSE)
fit <- function(m, g2) {
  m$grp <- relevel(factor(m$group_label), ref = g2)
  s <- summary(coxph(Surv(time, death) ~ grp, data = m))
  lr <- survdiff(Surv(time, death) ~ grp, data = m)
  c(s$conf.int[1, c(1, 3, 4)], pchisq(lr$chisq, 1, lower.tail = FALSE))
}
out <- bind_rows(lapply(c("08_HAIC+I_concurrent_vs_HAIC_then_I", "26_HAIC+I+T_concurrent_vs_HAIC_then_I+T",
                          "11_HAIC+I_concurrent_vs_HAIC+I+T_concurrent", "17_HAIC_then_I_vs_HAIC_then_I+T",
                          "16_HAIC_then_I_vs_HAIC+I+T_concurrent"), function(k) {
  r <- fin %>% filter(Comparison == k)
  m <- read_csv(file.path(PSM, sprintf("matched_ids_%s.csv", k)), show_col_types = FALSE) %>%
    select(patient_id, group_label, subclass) %>% inner_join(ad, by = "patient_id")
  stopifnot(nrow(m) == r$N1_after + r$N2_after)
  p <- fit(m %>% mutate(time = os_months), r$Group2)
  stopifnot(all(abs(p[1:3] - c(r$HR, r$CI_lower, r$CI_upper)) < 6e-4), abs(p[4] - r$P_value) < 6e-5)
  ml <- m %>% filter(!subclass %in% subclass[os_months <= LM]) %>% mutate(time = os_months - LM)
  l <- fit(ml, r$Group2)
  data.frame(Comparison = k, pairs_primary = nrow(m) / 2, pairs_landmark = nrow(ml) / 2,
             HR_primary = p[1], lo_primary = p[2], hi_primary = p[3], p_primary = p[4],
             HR_lm = l[1], lo_lm = l[2], hi_lm = l[3], p_lm = l[4])
}))
write_csv(out, file.path(OUT, "psm_landmark42.csv"))
print(out %>% mutate(across(where(is.numeric), ~ round(., 4))), row.names = FALSE)

# ---------------------------------------------------------------- residual immortal time in deferred groups
dd <- raw %>% filter(main_group %in% c("HAIC_then_I", "HAIC_then_T", "HAIC_then_I+T")) %>%
  mutate(days = case_when(main_group == "HAIC_then_I" ~ days_haic_to_immune,
                          main_group == "HAIC_then_T" ~ days_haic_to_target,
                          TRUE ~ pmin(days_haic_to_immune, days_haic_to_target, na.rm = TRUE))) %>%
  group_by(main_group) %>%
  summarise(n = n(), min = min(days, na.rm = TRUE), q1 = quantile(days, .25, na.rm = TRUE),
            median = median(days, na.rm = TRUE), q3 = quantile(days, .75, na.rm = TRUE),
            gt90 = sum(days > 90, na.rm = TRUE), na = sum(is.na(days)))
write_csv(dd, file.path(OUT, "deferral_days.csv"))
cat("\nDays from first HAIC to first systemic dose, deferred groups\n"); print(dd)
