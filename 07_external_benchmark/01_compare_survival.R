#!/usr/bin/env Rscript
# Step 2 - Comparator-representativeness analysis (Option 2):
# Is the SYSUCC HAIC+I+T concurrent arm an outlier vs a multi-center concurrent
# benchmark? Crude + case-mix-adjusted Cox, IPTW standardization, RMST.
suppressPackageStartupMessages({
  library(survival); library(tableone); library(survRM2)
  library(WeightIt); library(cobalt)
})
.args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", .args[grep("^--file=", .args)])
if (!length(.self)) stop("run via `Rscript 01_compare_survival.R`, not `-e source()`")
SCRIPT_DIR <- dirname(normalizePath(.self))
.COMMON_DIR <- normalizePath(file.path(SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))  # workspace layout (see common/paths.R)
od <- EXTERNAL_DIR
d <- read.csv(file.path(od, "data/pooled_concurrent_highrisk.csv"), stringsAsFactors = FALSE)

d$cohort  <- factor(d$cohort, levels = c("SYSUCC", "External"))
d$is_ext  <- as.integer(d$cohort == "External")
d$os_yr   <- d$os_days / 365.25
catv <- c("sex","hbv","child_pugh_grade_AB","albi_grade23","bclc_stage",
          "tumor_count_cat","pvtt_cat","distant_metastasis","ascites_bin","afp_high")
for (v in catv) d[[v]] <- factor(d[[v]])
covs <- c("age","sex","child_pugh_score","albi_score","bclc_stage",
          "tumor_max_diameter_cm","tumor_count_cat","pvtt_cat","distant_metastasis",
          "ascites_bin","log_afp","nlr")

sink(file.path(od, "results/step2_compare_log.txt"))
cat("Pooled N =", nrow(d), " (SYSUCC", sum(d$cohort=="SYSUCC"),
    "/ External", sum(d$cohort=="External"), ")\n")
cat("Events: SYSUCC", sum(d$os_event[d$cohort=="SYSUCC"]),
    " External", sum(d$os_event[d$cohort=="External"]), "\n\n")

## ---- 1. Baseline table with SMD --------------------------------------------
tab <- CreateTableOne(vars = c("age","sex","hbv","child_pugh_score","child_pugh_grade_AB",
        "albi_score","albi_grade23","alb","tbil","alt","ast","pt","bclc_stage",
        "tumor_max_diameter_cm","tumor_count_cat","pvtt_cat","distant_metastasis",
        "ascites_bin","afp","afp_high","nlr"),
        strata = "cohort", data = d, addOverall = TRUE, test = FALSE)
tp <- print(tab, smd = TRUE, printToggle = FALSE, noSpaces = TRUE, contDigits = 1)
write.csv(tp, file.path(od, "results/table1_baseline_smd.csv"))
cat("=== Baseline (SMD = crude imbalance SYSUCC vs External) ===\n")
print(tp[, c("SYSUCC","External","SMD")], quote = FALSE)

## ---- 2. Crude survival -----------------------------------------------------
km <- survfit(Surv(os_days, os_event) ~ cohort, data = d)
cat("\n=== Median OS (days) ===\n"); print(km)
lm_days <- c(180, 365, 730)
sm <- summary(km, times = lm_days, extend = TRUE)
land <- data.frame(cohort = sub("cohort=","",sm$strata), days = sm$time,
                   surv = round(sm$surv,3), lcl = round(sm$lower,3), ucl = round(sm$upper,3))
cat("\n=== Crude landmark survival (6/12/24 mo) ===\n"); print(land)
cox_crude <- coxph(Surv(os_days, os_event) ~ cohort, data = d)
hc <- summary(cox_crude)$conf.int["cohortExternal", c("exp(coef)","lower .95","upper .95")]
pc <- summary(cox_crude)$coef["cohortExternal","Pr(>|z|)"]
cat(sprintf("\nCrude HR (External vs SYSUCC) = %.2f [%.2f-%.2f], p=%.3f\n",
            hc[1],hc[2],hc[3],pc))
lr <- survdiff(Surv(os_days, os_event) ~ cohort, data = d)
cat(sprintf("Log-rank p = %.3f\n", 1 - pchisq(lr$chisq, 1)))

## ---- 3. Case-mix adjusted Cox (HEADLINE) -----------------------------------
dc <- d[complete.cases(d[, c("os_days","os_event","cohort", covs)]), ]
cat(sprintf("\n=== Case-mix adjusted Cox (complete cases N=%d; ext=%d) ===\n",
            nrow(dc), sum(dc$cohort=="External")))
fadj <- as.formula(paste("Surv(os_days, os_event) ~ cohort +", paste(covs, collapse=" + ")))
cox_adj <- coxph(fadj, data = dc)
ha <- summary(cox_adj)$conf.int["cohortExternal", c("exp(coef)","lower .95","upper .95")]
pa <- summary(cox_adj)$coef["cohortExternal","Pr(>|z|)"]
cat(sprintf("ADJUSTED HR (External vs SYSUCC) = %.2f [%.2f-%.2f], p=%.3f\n",
            ha[1],ha[2],ha[3],pa))
cat("(CI crossing 1 => concurrent OS comparable after accounting for case-mix)\n")
zph <- cox.zph(cox_adj)
cat(sprintf("PH global test p = %.3f\n", zph$table["GLOBAL","p"]))

## ---- 4. IPTW standardization to SYSUCC case-mix (ATT) -----------------------
w <- weightit(as.formula(paste("is_ext ~", paste(covs, collapse=" + "))),
              data = dc, method = "glm", estimand = "ATT")
dc$wt <- w$weights
bal <- bal.tab(w, un = TRUE, m.threshold = 0.1)
cat("\n=== Weighted balance (ATT, target=SYSUCC); max|SMD| ===\n")
adj_smd <- bal$Balance$Diff.Adj
cat(sprintf("max|SMD| unweighted = %.3f ; weighted = %.3f\n",
            max(abs(bal$Balance$Diff.Un), na.rm=TRUE), max(abs(adj_smd), na.rm=TRUE)))
write.csv(bal$Balance, file.path(od, "results/iptw_balance.csv"))

cox_w <- coxph(Surv(os_days, os_event) ~ cohort, data = dc, weights = wt, robust = TRUE)
hw <- summary(cox_w)$conf.int["cohortExternal", c("exp(coef)","lower .95","upper .95")]
pw <- summary(cox_w)$coef["cohortExternal","Pr(>|z|)"]
cat(sprintf("IPTW-standardized HR (External vs SYSUCC) = %.2f [%.2f-%.2f], p=%.3f\n",
            hw[1],hw[2],hw[3],pw))
kmw <- survfit(Surv(os_days, os_event) ~ cohort, data = dc, weights = dc$wt)
smw <- summary(kmw, times = lm_days, extend = TRUE)
landw <- data.frame(cohort = sub("cohort=","",smw$strata), days = smw$time,
                    surv = round(smw$surv,3))
cat("\n=== IPTW-standardized landmark survival ===\n"); print(landw)

## ---- 5. RMST (crude, unweighted; no PH assumption) ------------------------
tau <- floor(min(max(d$os_days[d$cohort=="SYSUCC"]),
                 max(d$os_days[d$cohort=="External"]))) / 365.25
tau <- min(tau, 3)
cat(sprintf("\n=== RMST at tau = %.2f yr (crude, unweighted) ===\n", tau))
rm <- rmst2(time = d$os_yr, status = d$os_event, arm = d$is_ext, tau = tau)
print(round(rm$unadjusted.result, 3))

## ---- 6. Export survival-curve data for plotting -----------------------------
expcurve <- function(fit, type){
  s <- summary(fit, times = seq(0, 1095, by = 15), extend = TRUE)
  data.frame(type = type, cohort = sub("cohort=","",s$strata),
             days = s$time, surv = s$surv,
             lcl = ifelse(is.null(s$lower), NA, s$lower),
             ucl = ifelse(is.null(s$upper), NA, s$upper))
}
cd <- rbind(expcurve(km, "crude"), expcurve(kmw, "iptw_standardized"))
write.csv(cd, file.path(od, "results/km_curve_data.csv"), row.names = FALSE)

## summary table of estimands (IPTW = primary case-mix standardisation)
res <- data.frame(
  estimand = c("Crude","IPTW-standardized (ATT)","Case-mix adjusted (Cox)"),
  HR_external_vs_sysucc = round(c(hc[1], hw[1], ha[1]), 2),
  CI_low = round(c(hc[2], hw[2], ha[2]), 2),
  CI_high = round(c(hc[3], hw[3], ha[3]), 2),
  p = round(c(pc, pw, pa), 3))
write.csv(res, file.path(od, "results/hr_summary.csv"), row.names = FALSE)
cat("\n=== HR summary (External vs SYSUCC) ===\n"); print(res)
sink()
cat("Step2 done. See results/step2_compare_log.txt\n")
