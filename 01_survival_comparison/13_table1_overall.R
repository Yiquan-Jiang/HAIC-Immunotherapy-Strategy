#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
#
# 生成发表用 Table 1（全队列描述性总表，含第 8 组 Systemic I+T）
# —— 从 12_baseline_tables_and_love_plots.R 的 Table S0 段落抽取，只做这一张表，
#    修正发表口径：标题 "Table 1"、caption 动态 N（含 Systemic I+T = 4,455）、无 ** 标记。
#
# 输出：
#   results/tables_8group/table_s0_overall_descriptive.docx   （覆盖旧的、caption N 错误的版本）
#   <workspace>/tables/table_1_overall_descriptive.docx （发表副本）

library(tidyverse)
library(gtsummary)
library(flextable)
library(officer)

.SCRIPT_DIR <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(gsub("~\\+~", " ", f[1]))) else getwd()
})
.COMMON_DIR <- normalizePath(file.path(.SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))  # workspace layout (see common/paths.R)
BASE_DIR <- WORKSPACE   # data/, results/, figures/ live under the workspace
PUB_DIR   <- TABLES_DIR
DATA_DIR  <- file.path(BASE_DIR, "data")
TABLE_DIR <- file.path(BASE_DIR, "results", "tables_8group")
dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)

# 八组命名单一真相源
source(file.path(.COMMON_DIR, "group_names.R"))

GROUP_ORDER <- c(
  "HAIC_alone", "HAIC+I_concurrent", "HAIC_then_I",
  "HAIC+T_concurrent", "HAIC_then_T",
  "HAIC+I+T_concurrent", "HAIC_then_I+T", "Systemic_I+T"
)

# ── 读取并整合数据（与 step6 一致）────────────────────────────────────
analysis_data <- read_csv(
  file.path(DATA_DIR, "analysis_ready_8group.csv"), show_col_types = FALSE
) %>%
  filter(os_months >= 0) %>%
  mutate(group = factor(main_group, levels = GROUP_ORDER)) %>%
  filter(!is.na(group))

cat(sprintf("有效患者: %d\n", nrow(analysis_data)))

# ── 变量列表（与 step6 一致）──────────────────────────────────────────
VARS_DEMO    <- c("age", "sex", "etiology")
VARS_TUMOR   <- c("tumor_max_diameter_cm", "tumor_size_category",
                  "tumor_count_category", "pvtt_classification",
                  "hvtt", "ivc_or_ra_thrombus",
                  "distant_metastasis", "lymph_node_metastasis")
VARS_LIVER   <- c("alt", "ast", "tbil", "dbil", "alb", "pt", "inr")
VARS_HEMA    <- c("plt", "hb", "wbc", "creatinine")
VARS_MARKERS <- c("afp", "afp_high", "pivka", "pivka_high")
VARS_SCORES  <- c("albi_score", "albi_grade",
                  "child_pugh_score", "child_pugh_grade",
                  "bclc_stage", "ascites", "varices")
VARS_INFLAM  <- c("neut", "lymph", "mono", "nlr", "plr")

ALL_VARS <- c(VARS_DEMO, VARS_TUMOR, VARS_LIVER,
              VARS_HEMA, VARS_MARKERS, VARS_SCORES, VARS_INFLAM)

CONT_VARS <- c("age", "tumor_max_diameter_cm",
               "alt", "ast", "tbil", "dbil", "alb", "pt", "inr",
               "plt", "hb", "wbc", "creatinine",
               "afp", "pivka", "albi_score", "child_pugh_score",
               "neut", "lymph", "mono", "nlr", "plr")

CAT_VARS <- c("sex", "etiology",
              "tumor_size_category", "tumor_count_category",
              "pvtt_classification", "hvtt", "ivc_or_ra_thrombus",
              "distant_metastasis", "lymph_node_metastasis",
              "afp_high", "pivka_high",
              "albi_grade", "child_pugh_grade", "bclc_stage",
              "ascites", "varices")

VAR_LABELS <- list(
  age = "Age (years)", sex = "Sex", etiology = "Etiology",
  tumor_max_diameter_cm = "Max Tumor Diameter (cm)",
  tumor_size_category = "Tumor Size (≤10 / >10 cm)",
  tumor_count_category = "Tumor Number",
  pvtt_classification = "PVTT", hvtt = "HVTT",
  ivc_or_ra_thrombus = "IVC/RA Thrombus",
  distant_metastasis = "Distant Metastasis",
  lymph_node_metastasis = "Lymph Node Metastasis",
  alt = "ALT (U/L)", ast = "AST (U/L)",
  tbil = "Total Bilirubin (umol/L)", dbil = "Direct Bilirubin (umol/L)",
  alb = "Albumin (g/L)", pt = "Prothrombin Time (s)", inr = "INR",
  plt = "Platelet (x10^9/L)", hb = "Hemoglobin (g/L)",
  wbc = "WBC (x10^9/L)", creatinine = "Creatinine (umol/L)",
  afp = "AFP (ng/mL)", afp_high = "AFP > 400 ng/mL",
  pivka = "PIVKA-II (mAU/mL)", pivka_high = "PIVKA-II > 8000 mAU/mL",
  albi_score = "ALBI Score", albi_grade = "ALBI Grade",
  child_pugh_score = "Child-Pugh Score", child_pugh_grade = "Child-Pugh Grade",
  bclc_stage = "BCLC Stage", ascites = "Ascites",
  varices = "Esophagogastric Varices",
  neut = "Neutrophil (x10^9/L)", lymph = "Lymphocyte (x10^9/L)",
  mono = "Monocyte (x10^9/L)", nlr = "NLR", plr = "PLR"
)

VAR_GROUPING <- list(
  "Demographics & Etiology"        = VARS_DEMO,
  "Tumor Characteristics"          = VARS_TUMOR,
  "Liver & Synthetic Function"     = VARS_LIVER,
  "Hematology & Renal Function"    = VARS_HEMA,
  "Tumor Markers"                  = VARS_MARKERS,
  "Liver Reserve Scores & Staging" = VARS_SCORES,
  "Inflammatory Indices"           = VARS_INFLAM
)

ABBREV_FOOTNOTE <- paste(
  "Abbreviations: ALT, alanine aminotransferase; AST, aspartate aminotransferase;",
  "TBIL, total bilirubin; DBIL, direct bilirubin; ALB, albumin; PT, prothrombin time;",
  "INR, international normalized ratio; PLT, platelet count; HB, hemoglobin;",
  "WBC, white blood cell count; AFP, alpha-fetoprotein;",
  "PIVKA-II, protein induced by vitamin K absence or antagonist-II;",
  "ALBI, albumin-bilirubin; BCLC, Barcelona Clinic Liver Cancer;",
  "PVTT, portal vein tumor thrombus; HVTT, hepatic vein tumor thrombus;",
  "IVC/RA, inferior vena cava/right atrium; NLR, neutrophil-to-lymphocyte ratio;",
  "PLR, platelet-to-lymphocyte ratio;",
  "HAIC, hepatic arterial infusion chemotherapy;",
  "I, immunotherapy; T, antiangiogenic therapy.",
  "Continuous variables are presented as median (IQR); categorical variables as n (%).",
  sep = " "
)

BINARY_YES_NO <- c("hvtt", "ivc_or_ra_thrombus",
                   "distant_metastasis", "lymph_node_metastasis",
                   "afp_high", "pivka_high", "varices")

compact_flextable <- function(ft, font_size = 7.5, footnote = NULL) {
  ft <- ft %>%
    fontsize(size = font_size, part = "all") %>%
    font(fontname = "Arial", part = "all") %>%
    padding(padding.top = 1, padding.bottom = 1, part = "body") %>%
    padding(padding.top = 3, padding.bottom = 3, part = "header") %>%
    line_spacing(space = 1, part = "all") %>%
    set_table_properties(layout = "autofit", width = 1) %>%
    theme_booktabs()
  if (!is.null(footnote)) {
    ft <- ft %>%
      add_footer_lines(footnote) %>%
      fontsize(size = 6.5, part = "footer") %>%
      font(fontname = "Arial", part = "footer") %>%
      color(color = "#555555", part = "footer") %>%
      padding(padding.top = 4, padding.bottom = 2, part = "footer")
  }
  ft
}

portrait_section <- prop_section(
  page_size = page_size(orient = "portrait", width = 8.27, height = 11.69),
  page_margins = page_mar(top = 0.8, bottom = 0.8, left = 0.8, right = 0.8)
)

# ── 治疗分组标签（取自命名真相源的全称形式）────────────────────────────
GROUP_LABELS <- GROUP_FULL[GROUP_ORDER]

desc_data <- analysis_data %>%
  mutate(
    afp   = round(afp,   1),
    pivka = round(pivka, 1),
    treatment_group = factor(
      GROUP_LABELS[as.character(main_group)],
      levels = unname(GROUP_LABELS)
    )
  )

VARS_TREAT    <- "treatment_group"
ALL_VARS_S0   <- c(VARS_TREAT, ALL_VARS)
CONT_VARS_S0  <- CONT_VARS
CAT_VARS_S0   <- c("treatment_group", CAT_VARS)
VAR_LABELS_S0 <- c(list(treatment_group = "Treatment Group"), VAR_LABELS)
VAR_GROUPING_S0 <- c(list("Treatment Pattern" = VARS_TREAT), VAR_GROUPING)

N_TOTAL <- nrow(desc_data)
CAPTION <- sprintf(
  "Table 1. Baseline Characteristics of the Overall Cohort (N = %s)",
  format(N_TOTAL, big.mark = ",")
)

tbl_s0 <- desc_data %>%
  select(all_of(ALL_VARS_S0)) %>%
  tbl_summary(
    label    = VAR_LABELS_S0,
    type     = list(
      all_of(CONT_VARS_S0) ~ "continuous",
      all_of(CAT_VARS_S0)  ~ "categorical"
    ),
    statistic = list(
      all_continuous()  ~ "{median} ({p25}, {p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      all_continuous()  ~ 1,
      all_categorical() ~ c(0, 1)
    ),
    missing = "no"
  )

yn_s0 <- intersect(BINARY_YES_NO, ALL_VARS_S0)
if (length(yn_s0) > 0) {
  tbl_s0 <- tbl_s0 %>%
    remove_row_type(variables = all_of(yn_s0), type = "level", level_value = "No")
}

for (grp_name in names(VAR_GROUPING_S0)) {
  grp_vars <- intersect(VAR_GROUPING_S0[[grp_name]], ALL_VARS_S0)
  if (length(grp_vars) == 0) next
  tbl_s0 <- tbl_s0 %>%
    add_variable_group_header(header = grp_name, variables = all_of(grp_vars))
}

tbl_s0 <- tbl_s0 %>%
  bold_labels() %>%
  modify_header(label = "**Variable**") %>%
  modify_caption(CAPTION)

tbl_s0_ft <- as_flex_table(tbl_s0) %>%
  compact_flextable(font_size = 7.5, footnote = ABBREV_FOOTNOTE)

doc_s0 <- read_docx() %>%
  body_add_par("Table 1. Baseline Characteristics of the Overall Cohort", style = "heading 1") %>%
  body_add_flextable(tbl_s0_ft, split = TRUE) %>%
  body_end_block_section(block_section(portrait_section))

out_results <- file.path(TABLE_DIR, "table_s0_overall_descriptive.docx")
out_pub     <- file.path(PUB_DIR,   "table_1_overall_descriptive.docx")
print(doc_s0, target = out_results)
print(doc_s0, target = out_pub)
cat(sprintf("已保存:\n  %s\n  %s\n", out_results, out_pub))
cat(sprintf("caption: %s\n", CAPTION))
