#!/usr/bin/env Rscript
# 15_rmst_bootstrap_ci.R — bootstrap confidence intervals for the CBPS-IPTW RMST differences of 02_iptw_cbps_survival.R
#
# survfit(weights = ) treats the weights as case weights. Under the ATE estimand each group's weights sum to roughly the
# whole cohort, so the model-based standard errors written by script 02 are several times too small. Here they are
# replaced by a patient-level bootstrap stratified by treatment group (RMST_BOOT_B, default 1000); every patient keeps
# the full-sample truncated CBPS weight, which for ATE weighting is generally conservative (Austin, Stat Med
# 2016;35:5642). RMST_BOOT_REFIT=1 re-estimates CBPS and the truncation in every resample (slow).
# Point estimates are unchanged (asserted against script 02). Per-difference CI = bootstrap percentile; P = Wald z from
# the bootstrap SE, Holm and BH within each horizon; global test = Wald chi-square with the bootstrap covariance.
#
# Overwrites, after saving the model-SE versions once as *.model_se_bak.csv, in results/psm_vs_template_8group/:
#   iptw_rmst_diff.csv, iptw_rmst.csv, iptw_landmark.csv, iptw_global_test.csv (RMST_global_tau* rows)
# and writes iptw_rmst_bootstrap_reps.csv (replicates). Run after script 02 and before 05_rmst_and_landmark.py.
# Usage: EIGHT_GROUP=1 Rscript 15_rmst_bootstrap_ci.R

suppressMessages({
  library(tidyverse); library(WeightIt); library(survival); library(parallel)
})

.SCRIPT_DIR <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(gsub("~\\+~", " ", f[1]))) else getwd()
})
.COMMON_DIR <- normalizePath(file.path(.SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))  # workspace layout (see common/paths.R)
BASE_DIR <- WORKSPACE
stopifnot(Sys.getenv("EIGHT_GROUP") == "1")
OUT <- file.path(BASE_DIR, "results", "psm_vs_template_8group")
B    <- as.integer(Sys.getenv("RMST_BOOT_B", "1000"))
SEED <- 20261211L
NCORE <- as.integer(Sys.getenv("RMST_BOOT_CORES", "4"))
REFIT <- Sys.getenv("RMST_BOOT_REFIT", "0") == "1"   # 0 = weights held at their full-sample values (see header)
REF <- "HAIC_alone"
GROUP_ORDER <- c("HAIC_alone", "HAIC+I_concurrent", "HAIC_then_I", "HAIC+T_concurrent", "HAIC_then_T",
                 "HAIC+I+T_concurrent", "HAIC_then_I+T", "Systemic_I+T")

# ---- data and covariates: identical to 02_iptw_cbps_survival.R ---------------------------------
d0 <- read_csv(file.path(BASE_DIR, "data", "analysis_ready_8group.csv"), show_col_types = FALSE) %>%
  filter(os_months >= 0) %>%
  mutate(group = factor(main_group, levels = GROUP_ORDER),
         death_status = case_when(death_status %in% c("Yes", "1", "TRUE", "yes") ~ 1L,
                                  death_status %in% c("No", "0", "FALSE", "no") ~ 0L,
                                  TRUE ~ as.integer(as.numeric(death_status)))) %>%
  filter(!is.na(group)) %>%
  mutate(afp_cat = factor(case_when(afp < 20 ~ 0L, afp < 400 ~ 1L, TRUE ~ 2L)),
         pivka_log = log10(pmax(pivka, 0.01) + 1),
         tbil_log = log10(pmax(tbil, 0.01) + 1),
         tumor_gt10cm = if_else(tumor_max_diameter_cm > 10, 1L, 0L),
         tumor_multiple = if_else(tumor_count_category == ">3", 1L, 0L),
         pvtt_grade_cat = factor(case_when(pvtt_classification == "Absent" ~ 0L,
                                           pvtt_classification == "Vp1/2" ~ 1L,
                                           pvtt_classification == "Vp3/4" ~ 2L, TRUE ~ 0L)),
         hvtt_present = if_else(hvtt == "Yes", 1L, 0L),
         ivc_ra_present = if_else(ivc_or_ra_thrombus == "Yes", 1L, 0L),
         distant_meta_bin = if_else(distant_metastasis == "Yes", 1L, 0L),
         lymph_meta_bin = if_else(lymph_node_metastasis == "Yes", 1L, 0L),
         ascites_bin = if_else(ascites != "Absent", 1L, 0L),
         varices_bin = if_else(varices == "Yes", 1L, 0L),
         albi_23_fac = factor(if_else(as.integer(albi_grade) >= 2L, 1L, 0L)))
fml <- group ~ afp_cat + pivka_log + tumor_gt10cm + tumor_multiple + pvtt_grade_cat + hvtt_present +
  ivc_ra_present + distant_meta_bin + lymph_meta_bin + ascites_bin + varices_bin +
  albi_23_fac + tbil_log + alb + plt + age + tumor_max_diameter_cm + nlr
covs <- all.vars(fml)[-1]
d0 <- d0 %>% filter(complete.cases(across(all_of(covs))))
cat(sprintf("N = %d\n", nrow(d0))); print(table(d0$group))

old_diff <- read_csv(file.path(OUT, "iptw_rmst_diff.csv"), show_col_types = FALSE)
old_rmst <- read_csv(file.path(OUT, "iptw_rmst.csv"), show_col_types = FALSE)
old_lm   <- read_csv(file.path(OUT, "iptw_landmark.csv"), show_col_types = FALSE)
TAUS <- sort(unique(old_diff$tau)); LMT <- sort(unique(old_lm$time))

weights_of <- function(d) {
  w <- suppressWarnings(weightit(fml, data = d, method = "cbps", estimand = "ATE"))$weights
  pmin(pmax(w, quantile(w, 0.01)), quantile(w, 0.99))
}
stats_of <- function(d, w) {
  out <- c()
  for (g in GROUP_ORDER) {
    m <- d$group == g
    f <- survfit(Surv(os_months, death_status) ~ 1, data = d[m, ], weights = w[m])
    for (tau in TAUS) {
      tt <- c(0, f$time[f$time <= tau], tau); ss <- c(1, f$surv[f$time <= tau])
      out[sprintf("rmst|%s|%d", g, tau)] <- sum(ss * diff(tt))
    }
    for (t in LMT) {
      i <- which(f$time <= t)
      out[sprintf("surv|%s|%d", g, t)] <- if (length(i)) f$surv[max(i)] else 1
    }
  }
  for (tau in TAUS) for (g in setdiff(GROUP_ORDER, REF))
    out[sprintf("diff|%s|%d", g, tau)] <- out[sprintf("rmst|%s|%d", g, tau)] - out[sprintf("rmst|%s|%d", REF, tau)]
  out
}

# ---- point estimates: must reproduce script 02 -------------------------------------------------
# full-sample weights as saved by script 02 (the asserts below confirm they reproduce its RMST and survival estimates)
sw <- read_csv(file.path(OUT, "iptw_weights.csv"), show_col_types = FALSE)
stopifnot(nrow(sw) == nrow(d0), setequal(sw$patient_id, d0$patient_id))
w0 <- sw$iptw_weight[match(d0$patient_id, sw$patient_id)]
est <- stats_of(d0, w0)
for (i in seq_len(nrow(old_diff))) {
  r <- old_diff[i, ]
  stopifnot(abs(est[sprintf("diff|%s|%d", r$group, r$tau)] - r$rmstd) < 1e-6)
}
for (i in seq_len(nrow(old_lm))) {
  r <- old_lm[i, ]
  stopifnot(abs(est[sprintf("surv|%s|%d", r$group, r$time)] - r$surv) < 1e-6)
}
cat("Point estimates reproduce 02_iptw_cbps_survival.R (RMSTD and landmark survival).\n")

# ---- bootstrap ----------------------------------------------------------------------------------
idx_by_g <- split(seq_len(nrow(d0)), d0$group)
RNGkind("L'Ecuyer-CMRG"); set.seed(SEED)
t0 <- Sys.time()
reps <- mclapply(seq_len(B), function(b) {
  ii <- unlist(lapply(idx_by_g, function(ix) ix[sample.int(length(ix), length(ix), replace = TRUE)]))
  db <- d0[ii, ]
  r <- tryCatch(stats_of(db, if (REFIT) weights_of(db) else w0[ii]), error = function(e) NULL)
  if (is.null(r)) rep(NA_real_, length(est)) else r[names(est)]
}, mc.cores = NCORE, mc.set.seed = TRUE)
R <- do.call(rbind, reps); colnames(R) <- names(est)
n_fail <- sum(!complete.cases(R)); R <- R[complete.cases(R), , drop = FALSE]
cat(sprintf("Bootstrap: %d replicates usable, %d failed, %.1f min\n", nrow(R), n_fail,
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
pct <- function(k) unname(quantile(R[, k], c(.025, .975)))
bse <- function(k) sd(R[, k])
write_csv(as_tibble(R) %>% mutate(refit = REFIT), file.path(OUT, "iptw_rmst_bootstrap_reps.csv"))

# ---- back up model-SE files once, then overwrite ---------------------------------------------
for (f in c("iptw_rmst_diff.csv", "iptw_rmst.csv", "iptw_landmark.csv", "iptw_global_test.csv")) {
  bak <- file.path(OUT, sub("\\.csv$", ".model_se_bak.csv", f))
  if (!file.exists(bak)) file.copy(file.path(OUT, f), bak)
}

new_diff <- old_diff %>% rowwise() %>% mutate(
  se_rmstd = bse(sprintf("diff|%s|%d", group, tau)),
  ci_lo = pct(sprintf("diff|%s|%d", group, tau))[1],
  ci_hi = pct(sprintf("diff|%s|%d", group, tau))[2],
  P_value = 2 * pnorm(-abs(rmstd / se_rmstd))) %>% ungroup() %>%
  group_by(tau) %>% mutate(P_holm = p.adjust(P_value, "holm"), P_fdr = p.adjust(P_value, "BH")) %>% ungroup()
write_csv(new_diff, file.path(OUT, "iptw_rmst_diff.csv"))

new_rmst <- old_rmst %>% rowwise() %>% mutate(
  se = bse(sprintf("rmst|%s|%d", group, tau)),
  ci_lo = pct(sprintf("rmst|%s|%d", group, tau))[1],
  ci_hi = pct(sprintf("rmst|%s|%d", group, tau))[2]) %>% ungroup()
write_csv(new_rmst, file.path(OUT, "iptw_rmst.csv"))

new_lm <- old_lm %>% rowwise() %>% mutate(
  se_surv = bse(sprintf("surv|%s|%d", group, time)),
  ci_lo = pct(sprintf("surv|%s|%d", group, time))[1],
  ci_hi = pct(sprintf("surv|%s|%d", group, time))[2]) %>% ungroup()
write_csv(new_lm, file.path(OUT, "iptw_landmark.csv"))

gt <- read_csv(file.path(OUT, "iptw_global_test.csv"), show_col_types = FALSE)
for (tau in TAUS) {
  ks <- sprintf("diff|%s|%d", setdiff(GROUP_ORDER, REF), tau)
  cv <- est[ks]; S <- cov(R[, ks])
  chi <- as.numeric(t(cv) %*% solve(S) %*% cv)
  i <- which(gt$Test == sprintf("RMST_global_tau%d", tau)); stopifnot(length(i) == 1)
  gt$Statistic[i] <- chi; gt[[names(gt)[4]]][i] <- pchisq(chi, length(ks), lower.tail = FALSE)
}
write_csv(gt, file.path(OUT, "iptw_global_test.csv"))

cat("\nRMSTD vs HAIC alone (bootstrap percentile 95% CI; P Holm):\n")
print(new_diff %>% transmute(group, tau, rmstd = round(rmstd, 2), ci = sprintf("%.2f to %.2f", ci_lo, ci_hi),
                             old_ci = sprintf("%.2f to %.2f", old_diff$ci_lo, old_diff$ci_hi),
                             P_holm = signif(P_holm, 3)), n = 30)
print(gt %>% filter(grepl("^RMST", Test)))
