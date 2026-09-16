#!/usr/bin/env Rscript
# Baseline table (house style: median [IQR] for continuous, n (%) for categorical,
# with SMD) comparing the two concurrent cohorts (SYSUCC vs multi-center External).
suppressPackageStartupMessages({ library(tableone) })
.args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", .args[grep("^--file=", .args)])
if (!length(.self)) stop("run via `Rscript 02_baseline_medians.R`, not `-e source()`")
SCRIPT_DIR <- dirname(normalizePath(.self))
.COMMON_DIR <- normalizePath(file.path(SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))  # workspace layout (see common/paths.R)
od <- EXTERNAL_DIR
d <- read.csv(file.path(od, "data/pooled_concurrent_highrisk.csv"), stringsAsFactors = FALSE)

d$cohort <- factor(d$cohort, levels = c("SYSUCC", "External"))
d$child_pugh_grade_AB <- factor(d$child_pugh_grade_AB, levels = c("A", "B/C"))
d$albi_grade23 <- factor(d$albi_grade23, levels = c("Grade1", "Grade2-3"))
d$bclc_stage <- factor(d$bclc_stage, levels = c("A", "B", "C"))
d$tumor_count_cat <- factor(d$tumor_count_cat, levels = c("Solitary", "2-3", ">3"))
d$pvtt_cat <- factor(d$pvtt_cat, levels = c("Absent", "Vp1/2", "Vp3/4"))
d$sex <- factor(d$sex, levels = c("Male", "Female"))
d$hbv <- factor(d$hbv, levels = c("No", "Yes"))
d$distant_metastasis <- factor(d$distant_metastasis, levels = c("No", "Yes"))
d$ascites_bin <- factor(d$ascites_bin, levels = c("Absent", "Present"))
d$afp_high <- factor(d$afp_high, levels = c("No", "Yes"))

vars <- c("age", "sex", "hbv", "child_pugh_score", "child_pugh_grade_AB",
          "albi_score", "albi_grade23", "alb", "tbil", "alt", "ast", "pt",
          "bclc_stage", "tumor_max_diameter_cm", "tumor_count_cat", "pvtt_cat",
          "distant_metastasis", "ascites_bin", "afp", "afp_high", "nlr")
nonnormal <- c("age", "child_pugh_score", "albi_score", "alb", "tbil", "alt", "ast",
               "pt", "tumor_max_diameter_cm", "afp", "nlr")
factorVars <- c("sex", "hbv", "child_pugh_grade_AB", "albi_grade23", "bclc_stage",
                "tumor_count_cat", "pvtt_cat", "distant_metastasis", "ascites_bin",
                "afp_high")

tab <- CreateTableOne(vars = vars, strata = "cohort", data = d,
                      factorVars = factorVars, test = FALSE)
m <- print(tab, nonnormal = nonnormal, smd = TRUE, printToggle = FALSE,
           noSpaces = TRUE, contDigits = 1, missing = TRUE)
write.csv(m, file.path(od, "results/tableS10_baseline_median_iqr.csv"))
cat("=== Table S10 (median [IQR] / n (%); SMD = SYSUCC vs External) ===\n")
print(m[, c("SYSUCC", "External", "SMD")], quote = FALSE)
