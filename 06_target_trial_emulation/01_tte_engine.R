#!/usr/bin/env Rscript
# =============================================================================
# 01_tte_engine.R — target trial emulation by clone-censor-weight, Cohorts A, B and D
# =============================================================================
#   A  cohort_7group_psm02          biomarker-guided deferred ICI                   vs early concurrent ICI
#   B  cohort_3matched              biomarker-guided deferred ICI + antiangiogenic  vs early concurrent ICI + antiangiogenic
#   D  cohort_adaptiveI_vs_triplet  biomarker-guided deferred ICI                   vs early concurrent ICI + antiangiogenic
# (Cohort C has its own time zero: 03_tte_cohort_c_first_ici.R.)
#
# Time zero   : first HAIC. Every eligible patient is cloned into both arms.
# Weights     : day-0 weight x monthly time-varying censoring weight, stabilised, truncated at the 99th percentile
#               within arm; both parts are re-estimated in every bootstrap replicate.
# Run         : Rscript 01_tte_engine.R [<data_dir>]      (switches: README.md in this folder)
# Arm names   : 'dynamic' is displayed as "Biomarker-guided"; the early-arm label is cfg$display_early.
# =============================================================================

Sys.setenv(LANG = "en_US.UTF-8")
Sys.setlocale("LC_ALL", "en_US.UTF-8")
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(survival)
  library(survey)
  library(cobalt)
  library(boot)
})

args_raw <- commandArgs(trailingOnly = FALSE)
fa_raw   <- args_raw[grepl("^--file=", args_raw)]
SCRIPT_DIR <- if (length(fa_raw)) dirname(normalizePath(sub("^--file=", "", fa_raw[1]))) else getwd()
.COMMON_DIR <- normalizePath(file.path(SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))  # workspace layout (see common/paths.R)
args_all <- commandArgs(trailingOnly = TRUE)
data_dir <- args_all[1]
if (is.na(data_dir) || data_dir == "") data_dir <- TIDY_DIR   # baseline / longitudinal tables
data_dir <- normalizePath(data_dir, winslash = "/", mustWork = FALSE)
project_root <- WORKSPACE
base_out_dir <- file.path(project_root, "output", "step3_tte", "IT_RULES_R_cohorts")
dir.create(base_out_dir, showWarnings = FALSE, recursive = TRUE)

# ── Shared parameters ────────────────────────────────────────────────────────
EARLY_GRACE_DAYS       <- 14
DYNAMIC_GRACE_DAYS     <- 90
# 仅用于 treatment_mode = "deferred_I_vs_deferred_IT"：判定触发后加的是
# ICI 单药还是 ICI+抗血管药的并用窗口，锚定在 ICI 起始日。
CONC_WINDOW_DAYS       <- 30

# TTE_IPCW_MINIMAL=1 时，删失模型改用这一精简变量集（业主 2026-08-09 指定）：
# 肿瘤负荷 + 血管侵犯 + 肝功能 + 肿瘤标志物 + 血小板。相对默认的 ps_vars
# 去掉了三对共线冗余（tumor_large↔最大径、afp_high↔log_afp、albi_grade↔albi_bl）
# 与人口学/常规生化。**只影响 IPCW，不影响 PS/IPTW 模型（仍用 ps_vars）。**
IPCW_VARS_MINIMAL <- c(
  "plt", "tumor_max_diameter_cm", "tumor_count_enc",
  "pvtt_grade", "hvtt_binary", "ivc_ra_binary",
  "metastasis_binary", "ascites_score_enc",
  "log_afp_bl", "log_pivka_bl", "albi_bl")
AFP_POST_TRIGGER_ABS   <- 20
PIVKA_POST_TRIGGER_ABS <- 40
AFP_POST_TRIGGER_RISE  <- 1.3
RMST_TAUS              <- c(6, 12, 24, 36)
N_BOOT                 <- 500
RANDOM_SEED            <- 42
IPCW_TRUNCATION        <- 0.99
EPSILON                <- 0.01
set.seed(RANDOM_SEED)

# ── Display label mapping (internal arm key -> user-facing label) ────────────
DISPLAY_DYN   <- "Biomarker-guided"
DISPLAY_EARLY <- "Early Combination"

# ── Cohort configurations ────────────────────────────────────────────────────
# `display_early` overrides DISPLAY_EARLY for the early-arm label in this cohort.
CONFIGS <- list(
  cohort_3matched = list(
    label            = "HAIC deferred I+T on-demand (IT_RULES_E3: route B cutpoints; PLR decline<22.93%)",
    out_subdir       = "cohort_3matched",
    matched_ids_csv  = "matched_ids_06_HAIC_alone_vs_HAIC_then_I+T.csv",
    concurrent_group = "HAIC+I+T_concurrent",
    treatment_mode   = "I_and_T",
    afp_trigger_pct  = -44.9836,
    plr_trigger      = Inf,   # E3：静态 pre-IT PLR 规则全面停用，只保留变化率规则（rule9）。
                         # 用 Inf 而非 NA：rule2 写作 !is.na(plr) && plr > plr_trigger，置 NA 会报错。
    albi_trigger     = NA_real_,  # 业主 2026-07-30 裁决：决策模型不纳入 ALBI。
                                  # 规则代码保留（rule8），置 NA 即失效，与 sii/nlr 同惯例。
                                  # 曾试值 -2.6433（pair_06/total_os/HR=0.85 下穿点）。
    # PLR-only 规则：SII = PLT x NLR，与 NLR 同源。全队列独立性检验显示
    # PLR 在 NLR 之上的增量信息 8/8 显著，NLR 在 PLR 之上仅 4/8，
    # 且 NLR 联合建模时衰减 35-90%。业主 2026-07-30 裁决只保留 PLR。
    sii_trigger      = NA_real_,
    nlr_trigger      = NA_real_,
    pivka_trigger_pct = -63.6703,
    # PLR 变化率规则（rule9）。E3：切点 = route B（composite 队列 + IPTW，与补充材料
    # Fig S5 同一模型）/ total_os / HR=1.0 交叉点。
    plr_chg_trigger_pct = -22.9272,
    use_lymph_node   = TRUE,
    display_early    = "Early Combination"
  ),
  cohort_7group_psm02 = list(
    label            = "HAIC deferred I on-demand (IT_RULES_E3: route B cutpoints; static PLR disabled, PLR decline<38.57%)",
    out_subdir       = "cohort_7group_psm02",
    matched_ids_csv  = "matched_ids_02_HAIC_alone_vs_HAIC_then_I.csv",
    concurrent_group = "HAIC+I_concurrent",
    treatment_mode   = "I_only",
    afp_trigger_pct  = -68.0816,
    plr_trigger      = Inf,   # E3：静态 pre-IT PLR 规则全面停用，只保留变化率规则（rule9）。
                         # 用 Inf 而非 NA：rule2 写作 !is.na(plr) && plr > plr_trigger，置 NA 会报错。
    albi_trigger     = NA_real_,  # 业主 2026-07-30 裁决：决策模型不纳入 ALBI（曾试值 -2.6834）。
    sii_trigger      = NA_real_,
    nlr_trigger      = NA_real_,
    pivka_trigger_pct = -69.8774,
    # PLR 变化率规则（rule9）。E3：切点 = route B（composite 队列 + IPTW，与补充材料
    # Fig S5 同一模型）/ total_os / HR=1.0 交叉点。
    plr_chg_trigger_pct = -38.5725,
    use_lymph_node   = TRUE,
    display_early    = "Early Combination"
  ),
  cohort_adaptiveI_vs_triplet = list(
    label            = "HAIC deferred I on-demand vs Early HAIC+I+T (IT_RULES_E3: route B cutpoints; static PLR disabled)",
    out_subdir       = "cohort_adaptiveI_vs_triplet",
    matched_ids_csv  = "matched_ids_02_HAIC_alone_vs_HAIC_then_I.csv",
    concurrent_group = "HAIC+I+T_concurrent",
    treatment_mode   = "I_only",
    afp_trigger_pct  = -68.0816,
    plr_trigger      = Inf,   # E3：静态 pre-IT PLR 规则全面停用，只保留变化率规则（rule9）。
                         # 用 Inf 而非 NA：rule2 写作 !is.na(plr) && plr > plr_trigger，置 NA 会报错。
    albi_trigger     = NA_real_,  # 业主 2026-07-30 裁决：决策模型不纳入 ALBI（曾试值 -2.6834）。
    sii_trigger      = NA_real_,
    nlr_trigger      = NA_real_,
    pivka_trigger_pct = -69.8774,
    # PLR 变化率规则（rule9）。E3：切点 = route B（composite 队列 + IPTW，与补充材料
    # Fig S5 同一模型）/ total_os / HR=1.0 交叉点。
    plr_chg_trigger_pct = -38.5725,
    use_lymph_node   = TRUE,
    display_early    = "Early Triplet (HAIC+I+T)"
  ),
  # (D) 对称双 dynamic 设计：两臂都是生物标志物导向的延迟策略，只差触发后
  #     加什么。无 early 臂，无 PSM 配对池。业主 2026-08-08 定：两臂各用
  #     自己 RCS 交互分析的 HR=1.0 切点；并用窗口 30 天，锚定 ICI 起始日。
  cohort_deferredI_vs_deferredIT = list(
    label            = "Deferred I vs deferred I+T, both biomarker-guided (IT_RULES_E3: route B cutpoints)",
    out_subdir       = "cohort_deferredI_vs_deferredIT",
    # 业主 2026-08-09 裁决：主分析改用 PSM 配对池而非全池。matched_ids_17 是
    # HAIC_then_I vs HAIC_then_I+T 的 1:1 配对（90 对），恰为本队列的头对头对比，
    # 且 180 人全部是真延迟者（无人在时间零点被删失），两臂克隆重合率由 88% 降至 48%。
    # 代价是精度：事件仅 31 v 25，CI 较全池版宽约 4 倍。全池版存档见
    # ../_tte_snap_cohortD_wholepool/。
    matched_ids_csv  = "matched_ids_17_HAIC_then_I_vs_HAIC_then_I+T.csv",
    # exclude_groups 仅在 matched_ids_csv 为 NULL（全池口径）时生效，保留备查。
    exclude_groups   = c("before_haic", "grey_zone"),
    treatment_mode   = "deferred_I_vs_deferred_IT",
    # 臂 1 = ICI 单药，用 route B 的 THEN_I（HAIC alone vs HAIC→ICI）切点
    afp_trigger_pct  = -68.0816,
    plr_trigger      = Inf,   # E3：静态 pre-IT PLR 规则全面停用，只保留变化率规则（rule9）。
                         # 用 Inf 而非 NA：rule2 写作 !is.na(plr) && plr > plr_trigger，置 NA 会报错。
    pivka_trigger_pct = -69.8774,
    # PLR 变化率规则（rule9）。E3：切点 = route B（composite 队列 + IPTW，与补充材料
    # Fig S5 同一模型）/ total_os / HR=1.0 交叉点。
    plr_chg_trigger_pct = -38.5725,
    albi_trigger     = NA_real_,
    sii_trigger      = NA_real_,
    nlr_trigger      = NA_real_,
    # 臂 2 = ICI+抗血管，用 route B 的 THEN_IT（HAIC alone vs HAIC→ICI+抗血管）切点
    it_afp_trigger_pct   = -44.9836,
    it_plr_trigger       = Inf,   # E3：静态 pre-IT PLR 规则停用（同臂 1）。
    it_pivka_trigger_pct = -63.6703,
    it_plr_chg_trigger_pct = -22.9272,
    use_lymph_node   = TRUE,
    display_dyn      = "Biomarker-guided ICI",
    display_early    = "Biomarker-guided ICI + antiangiogenic"
  )
)

# ── 可选环境变量覆盖（触发规则的探索性重跑） ─────────────────────────────────
# 后缀 _A  -> cohort_3matched（pair_06 切点）
# 后缀 _BC -> cohort_7group_psm02 + cohort_adaptiveI_vs_triplet（pair_02 切点）
#   TTE_NLR_*     nlr_trigger（静态 pre-IT NLR）
#   TTE_SII_*     sii_trigger（静态 pre-IT SII）
#   TTE_PLR_*     plr_trigger（静态 pre-IT PLR；设为 Inf 可关闭该规则）
#   TTE_PLRCHG_*  plr_chg_trigger_pct（PLR 变化率，rule9）
# TTE_OUT_SUFFIX  -> 追加到 out_subdir，避免覆盖既有 v7 结果
# 一个都不设 = 原 v7 行为，逐位相同。
env_num <- function(k) { v <- Sys.getenv(k); if (v == "") NA_real_ else as.numeric(v) }
ENV_KEYS <- c(nlr_trigger         = "TTE_NLR_",
              sii_trigger         = "TTE_SII_",
              plr_trigger         = "TTE_PLR_",
              plr_chg_trigger_pct = "TTE_PLRCHG_")
ENV_SUFFIX <- c(cohort_3matched = "A", cohort_7group_psm02 = "BC",
                cohort_adaptiveI_vs_triplet = "BC")
out_suffix <- Sys.getenv("TTE_OUT_SUFFIX")
for (nm in names(CONFIGS)) {
  if (nm %in% names(ENV_SUFFIX)) {
    for (fld in names(ENV_KEYS)) {
      v_ov <- env_num(paste0(ENV_KEYS[[fld]], ENV_SUFFIX[[nm]]))
      if (!is.na(v_ov)) CONFIGS[[nm]][[fld]] <- v_ov
    }
  }
  if (out_suffix != "")
    CONFIGS[[nm]]$out_subdir <- paste0(CONFIGS[[nm]]$out_subdir, out_suffix)
}
# TTE_ONLY=<name>[,<name>...] 只跑指定队列，逗号分隔；不设则全跑。
only_cfg <- Sys.getenv("TTE_ONLY", "cohort_7group_psm02,cohort_3matched,cohort_adaptiveI_vs_triplet")
if (only_cfg != "") {
  want <- trimws(strsplit(only_cfg, ",")[[1]])
  miss <- setdiff(want, names(CONFIGS))
  if (length(miss)) stop("TTE_ONLY 指定了不存在的队列: ", paste(miss, collapse = ", "))
  CONFIGS <- CONFIGS[want]
}

# Eligibility pool (TTE_FULL_POOL, default 1): every patient starting first-line HAIC without earlier systemic
# therapy, whatever treatment followed. TTE_FULL_POOL=0 restores the earlier pool (PSM-matched patients plus the
# concurrent group), which selects on treatment received after time zero.
if (Sys.getenv("TTE_FULL_POOL", "1") == "1") {
  for (nm in names(CONFIGS)) {
    CONFIGS[[nm]]$matched_ids_csv <- NULL
    CONFIGS[[nm]]$exclude_groups  <- "before_haic"
  }
}
# Drug-type adherence in Cohorts A and D (TTE_STRICT_TYPE, default 1): ICI-alone strategies require no antiangiogenic
# agent before ICI or within 30 days after it; the early arm of Cohort D requires ICI and an antiangiogenic agent
# started within 30 days of each other. Patients with a drug started before the first HAIC or without a start date
# are not eligible. TTE_STRICT_TYPE=0 judges adherence on ICI timing only.
if (Sys.getenv("TTE_STRICT_TYPE", "1") == "1") {
  for (nm in intersect(names(CONFIGS), c("cohort_7group_psm02", "cohort_adaptiveI_vs_triplet"))) {
    CONFIGS[[nm]]$strict_type <- TRUE
    CONFIGS[[nm]]$early_want  <- if (nm == "cohort_7group_psm02") "I_only" else "I_and_T"
  }
}

# =============================================================================
# Shared helper functions
# =============================================================================

normalize_pid <- function(x) trimws(as.character(x))

#' Two-layer IT-Rules trigger (v2: AFP, PLR, SII, NLR, PIVKA, meta, lymph node).
#' Layer 1 (pre_haic, cycle >= 3): trigger if any of the activated rules fire:
#'   - afp_chg_pct > afp_trigger_pct                               (always)
#'   - plr_t > plr_trigger                                         (always)
#'   - albi_t > albi_trigger                                       (if !NA)
#'   - sii_t > sii_trigger                                         (if !NA)
#'   - nlr   > nlr_trigger                                         (if !NA)
#'   - pivka_chg_pct > pivka_trigger_pct                           (if !NA)
#'   - baseline distant metastasis == 1, fires at cycle 3
#'   - baseline lymph node metastasis == 1, fires at cycle 3       (if map given)
#' Layer 2 (post_haic, untriggered): trigger if afp > AFP_POST_TRIGGER_ABS
#'                                   OR pivka > PIVKA_POST_TRIGGER_ABS.
compute_tte_it_triggers <- function(lon_df, post_df = NULL, bl_afp = NULL,
                                     afp_trigger_pct = -32.5,
                                     plr_trigger = 102.4,
                                     albi_trigger = NA_real_,
                                     sii_trigger = NA_real_,
                                     nlr_trigger = NA_real_,
                                     pivka_trigger_pct = NA_real_,
                                     plr_chg_trigger_pct = NA_real_,
                                     metastasis_map = NULL,
                                     lymph_node_map = NULL) {
  req <- c("patient_id", "haic_cycle", "days_from_start", "afp_chg_pct", "plr_t")
  miss <- setdiff(req, names(lon_df))
  if (length(miss)) stop("compute_tte_it_triggers: lon_df missing columns: ",
                         paste(miss, collapse = ", "))
  if (!is.na(sii_trigger)   && !"sii_t"          %in% names(lon_df))
    stop("compute_tte_it_triggers: sii_trigger set but lon_df missing 'sii_t'")
  if (!is.na(nlr_trigger)   && !"nlr"            %in% names(lon_df))
    stop("compute_tte_it_triggers: nlr_trigger set but lon_df missing 'nlr'")
  if (!is.na(pivka_trigger_pct) && !"pivka_chg_pct" %in% names(lon_df))
    stop("compute_tte_it_triggers: pivka_trigger_pct set but lon_df missing 'pivka_chg_pct'")
  if (!is.na(plr_chg_trigger_pct) && !"plr_chg_pct" %in% names(lon_df))
    stop("compute_tte_it_triggers: plr_chg_trigger_pct set but lon_df missing 'plr_chg_pct'")

  has_post <- !is.null(post_df) && nrow(post_df) > 0
  if (has_post) {
    post_req <- c("patient_id", "days_from_start", "afp", "afp_chg_pct")
    post_miss <- setdiff(post_req, names(post_df))
    if (length(post_miss)) stop("compute_tte_it_triggers: post_df missing columns: ",
                                paste(post_miss, collapse = ", "))
  }

  all_pids <- unique(lon_df$patient_id)
  if (has_post)       all_pids <- unique(c(all_pids, post_df$patient_id))
  if (!is.null(bl_afp)) all_pids <- unique(c(all_pids, names(bl_afp)))

  rows <- vector("list", length(all_pids))
  for (i in seq_along(all_pids)) {
    pid <- all_pids[i]
    sub <- lon_df[lon_df$patient_id == pid, , drop = FALSE]
    sub <- sub[order(sub$haic_cycle), , drop = FALSE]
    trig_day  <- NA_integer_
    trig_rule <- NA_character_

    has_meta <- !is.null(metastasis_map) &&
                pid %in% names(metastasis_map) &&
                !is.na(metastasis_map[[pid]]) &&
                metastasis_map[[pid]] == 1L
    has_ln   <- !is.null(lymph_node_map) &&
                pid %in% names(lymph_node_map) &&
                !is.na(lymph_node_map[[pid]]) &&
                lymph_node_map[[pid]] == 1L

    sub_eval <- sub[sub$haic_cycle >= 3L, , drop = FALSE]
    for (j in seq_len(nrow(sub_eval))) {
      ac  <- sub_eval$afp_chg_pct[j]
      plr <- sub_eval$plr_t[j]
      sii <- if ("sii_t"         %in% names(sub_eval)) sub_eval$sii_t[j]         else NA_real_
      nlv <- if ("nlr"           %in% names(sub_eval)) sub_eval$nlr[j]           else NA_real_
      piv <- if ("pivka_chg_pct" %in% names(sub_eval)) sub_eval$pivka_chg_pct[j] else NA_real_
      alb_v <- if ("albi_t"      %in% names(sub_eval)) sub_eval$albi_t[j]        else NA_real_
      plrc  <- if ("plr_chg_pct" %in% names(sub_eval)) sub_eval$plr_chg_pct[j]   else NA_real_
      rule1 <- !is.na(ac)  && ac  > afp_trigger_pct
      rule2 <- !is.na(plr) && plr > plr_trigger
      rule3 <- has_meta && sub_eval$haic_cycle[j] == 3L
      rule4 <- !is.na(sii_trigger)        && !is.na(sii) && sii > sii_trigger
      rule5 <- !is.na(nlr_trigger)        && !is.na(nlv) && nlv > nlr_trigger
      rule6 <- !is.na(pivka_trigger_pct)  && !is.na(piv) && piv > pivka_trigger_pct
      rule7 <- has_ln && sub_eval$haic_cycle[j] == 3L
      # ALBI 规则：pre-IT ALBI 评分越高（肝功能越差）越能从加用 ICI 获益。
      # 切点取本队列 route A RCS 的 HR=1.0 交叉点，与 PLR 同一口径（E2，有循环性，见 Limitations）。
      # 缺失不触发，交由 AFP/PLR/PIVKA 兜底（post_haic 时点 ALBI 可得率仅 33%）。
      rule8 <- !is.na(albi_trigger) && !is.na(alb_v) && alb_v > albi_trigger
      # PLR 变化率规则：PLR 相对基线的降幅不足（> 切点）即触发，语义与
      # AFP/PIVKA 变化率规则一致。切点取本队列 route A / total_os /
      # plr_change_pre_it 的 HR=1.0 交叉点（E2，有循环性，见 Limitations）。缺失不触发。
      rule9 <- !is.na(plr_chg_trigger_pct) && !is.na(plrc) && plrc > plr_chg_trigger_pct
      if (rule1 || rule2 || rule3 || rule4 || rule5 || rule6 || rule7 || rule8 || rule9) {
        trig_day <- as.integer(sub_eval$days_from_start[j])
        parts <- c(if (rule1) "afp",   if (rule2) "plr",
                   if (rule3) "meta",  if (rule4) "sii",
                   if (rule5) "nlr",   if (rule6) "pivka",
                   if (rule7) "ln",    if (rule8) "albi",
                   if (rule9) "plrchg")
        trig_rule <- paste0(
          "layer1_cycle", sub_eval$haic_cycle[j], "_",
          paste(parts, collapse = "+")
        )
        break
      }
    }

    if (is.na(trig_day) && has_post) {
      post_sub <- post_df[post_df$patient_id == pid, , drop = FALSE]
      post_sub <- post_sub[order(post_sub$days_from_start), , drop = FALSE]
      has_pivka_col <- "pivka" %in% names(post_sub)
      if (nrow(post_sub) >= 1L) {
        for (jp in seq_len(nrow(post_sub))) {
          cur_afp   <- post_sub$afp[jp]
          cur_pivka <- if (has_pivka_col) post_sub$pivka[jp] else NA_real_
          fire_afp   <- !is.na(cur_afp)   && cur_afp   > AFP_POST_TRIGGER_ABS
          fire_pivka <- !is.na(cur_pivka) && cur_pivka > PIVKA_POST_TRIGGER_ABS
          if (fire_afp || fire_pivka) {
            trig_day  <- as.integer(post_sub$days_from_start[jp])
            parts2 <- c(if (fire_afp) "afp", if (fire_pivka) "pivka")
            trig_rule <- paste0("layer2_post_haic_", paste(parts2, collapse = "+"))
            break
          }
        }
      }
    }

    rows[[i]] <- data.frame(
      patient_id = pid,
      trigger_day = trig_day,
      trigger_stage = if (is.na(trig_rule)) "never" else trig_rule,
      stringsAsFactors = FALSE
    )
  }
  bind_rows(rows)
}

fit_stabilized_ipcw <- function(df_arm, arm_name, covar_cols) {
  df <- df_arm
  df$uncensored <- 1L - df$censored
  p_uncens <- mean(df$uncensored)
  if (p_uncens == 1 || p_uncens == 0) {
    cat(sprintf("  %s: no artificial censoring -> IPCW=1.0\n", arm_name))
    return(rep(1.0, nrow(df)))
  }
  avail <- covar_cols[covar_cols %in% names(df)]
  for (v in avail) df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
  const_v <- avail[!sapply(avail, function(v) {
    x <- df[[v]]; !all(is.na(x)) && length(unique(x[!is.na(x)])) > 1
  })]
  avail <- setdiff(avail, const_v)
  cat(sprintf("  [IPCW/%s] \u5165\u6a21 %d: %s\n", arm_name, length(avail),
              paste(avail, collapse = ", ")))
  if (length(const_v))
    cat(sprintf("  [IPCW/%s] \u4e22\u5f03(\u5e38\u91cf) %d: %s\n", arm_name,
                length(const_v), paste(const_v, collapse = ", ")))
  time_cuts <- unique(quantile(df$os_m, probs = c(0.25, 0.5, 0.75), na.rm = TRUE))
  use_time <- FALSE
  if (length(time_cuts) >= 2) {
    df$time_cat <- tryCatch({
      tc <- cut(df$os_m, breaks = c(-Inf, time_cuts, Inf), include.lowest = TRUE)
      as.numeric(tc)
    }, error = function(e) NULL)
    use_time <- !is.null(df$time_cat) && length(unique(df$time_cat)) > 1
  }
  if (use_time) {
    fml_denom <- as.formula(paste("uncensored ~ time_cat +", paste(avail, collapse = " + ")))
    fml_numer <- uncensored ~ time_cat
  } else {
    fml_denom <- as.formula(paste("uncensored ~", paste(avail, collapse = " + ")))
    fml_numer <- uncensored ~ 1
  }
  m_denom <- tryCatch(
    glm(fml_denom, data = df, family = binomial(link = "logit")),
    error = function(e) tryCatch({
      fml_simple <- as.formula(paste("uncensored ~", paste(avail, collapse = " + ")))
      glm(fml_simple, data = df, family = binomial(link = "logit"))
    }, error = function(e2) {
      cat(sprintf("  %s: IPCW denom model failed, using intercept-only\n", arm_name))
      glm(uncensored ~ 1, data = df, family = binomial(link = "logit"))
    })
  )
  p_denom <- predict(m_denom, type = "response")
  p_denom <- pmin(pmax(p_denom, 0.05), 0.95)
  m_numer <- tryCatch(
    glm(fml_numer, data = df, family = binomial(link = "logit")),
    error = function(e) glm(uncensored ~ 1, data = df, family = binomial(link = "logit"))
  )
  p_numer <- predict(m_numer, type = "response")
  p_numer <- pmin(pmax(p_numer, 0.05), 0.95)
  sw <- p_numer / p_denom
  p_trunc <- quantile(sw, IPCW_TRUNCATION)
  sw <- pmin(sw, p_trunc)
  cat(sprintf("  %s: n_covars=%d (+time), uncensored_rate=%.3f, IPCW [%.3f, %.3f], mean=%.3f (trunc %.0fth)\n",
              arm_name, length(avail), p_uncens, min(sw), max(sw), mean(sw), IPCW_TRUNCATION * 100))
  return(sw)
}

weighted_rmst <- function(time, event, weights, tau) {
  df_tmp <- data.frame(T = time, E = event, W = weights) %>%
    filter(T > 0) %>% arrange(T)
  uniq_t <- sort(unique(df_tmp$T))
  surv <- 1.0
  at_risk_w <- sum(df_tmp$W)
  t_out <- 0.0
  s_out <- 1.0
  for (ti in uniq_t) {
    mask_t <- df_tmp$T == ti
    d_w <- sum(df_tmp$W[mask_t & df_tmp$E == 1])
    n_w <- sum(df_tmp$W[mask_t])
    if (at_risk_w > 0) surv <- surv * (1 - d_w / at_risk_w)
    at_risk_w <- at_risk_w - n_w
    t_out <- c(t_out, ti)
    s_out <- c(s_out, surv)
  }
  mask <- t_out <= tau
  tr <- t_out[mask]; sr <- s_out[mask]
  tr <- c(tr, tau)
  n_pts <- length(tr)
  area <- 0.0
  for (j in seq_len(n_pts - 1)) area <- area + sr[j] * (tr[j + 1] - tr[j])
  list(rmst = area, t_grid = t_out, s_grid = s_out)
}

compute_evalue <- function(hr_est) {
  if (is.na(hr_est)) return(NA)
  h <- if (hr_est >= 1) hr_est else 1 / hr_est
  h + sqrt(h * (h - 1))
}

# =============================================================================
# Time-varying IPCW (default; TTE_IPCW_TV=0 for the legacy model)  —  2026-09-15
# -----------------------------------------------------------------------------
# Motivation (paper-audit M2/M3): the default censoring model is one row per
# clone ("ever artificially censored" ~ baseline covariates + own follow-up-time
# quartile) with a single time-fixed weight, and the Cox model does not cluster
# the two clones of a patient. In TV mode:
#   * dynamic (biomarker-guided) arms: monthly person-period data, pooled
#     logistic model for "still uncensored in this interval" on time bins +
#     baseline covariates + biomarker changes known at the interval start
#     (AFP / PLR / PIVKA-II % change, LOCF), trigger status, cycles received;
#     stabilised cumulative weights, truncated at IPCW_TRUNCATION within arm.
#   * early-combination arm (censoring only at day 14): single logistic model
#     on baseline covariates (no follow-up-time term).
#   * Cox on (start, stop] counting-process rows with cluster = patient_id.
#   * weighted KM / RMST from survfit on the same rows (interval weights).
#   * bootstrap: patient-level resample, weights re-estimated per replicate,
#     all RMST horizons from one weighted curve per replicate.
# This is the default in the public release; TTE_IPCW_TV=0 selects the legacy
# clone-level censoring model (kept for comparison only).
# =============================================================================
TV_MODE        <- Sys.getenv("TTE_IPCW_TV", "1") == "1"   # public release: time-varying IPCW is the default; TTE_IPCW_TV=0 = legacy clone-level model
TV_TBIN_BREAKS <- c(-Inf, 3, 6, 12, 24, Inf)   # months, [a, b)
TV_PROB_FLOOR  <- 0.01                          # floor for per-interval probabilities
if (Sys.getenv("TTE_N_BOOT") != "") N_BOOT <- as.integer(Sys.getenv("TTE_N_BOOT"))

tv_locf <- function(x) {
  ok <- !is.na(x)
  if (!any(ok)) return(x)
  pos <- cummax(ifelse(ok, seq_along(x), 0L))
  out <- x[pmax(pos, 1L)]
  out[pos == 0L] <- NA
  out
}

# ALBI score (Johnson et al.): 0.66 * log10(total bilirubin, umol/L) - 0.085 * albumin (g/L).
tv_albi_johnson <- function(tbil, alb) {
  tbil <- suppressWarnings(as.numeric(tbil)); alb <- suppressWarnings(as.numeric(alb))
  ifelse(!is.na(tbil) & tbil > 0 & !is.na(alb), 0.66 * log10(tbil) - 0.085 * alb, NA_real_)
}

# One measurement table per patient: pre-HAIC cycle labs + post-HAIC monitoring.
tv_build_meas <- function(lon, post_haic_df, bl_biomarkers) {
  pre <- lon %>% transmute(patient_id, day = days_from_start, is_cycle = 1L,
                           afp_chg = afp_chg_pct, plr_chg = plr_chg_pct,
                           pivka_chg = pivka_chg_pct,
                           albi_lv = tv_albi_johnson(tbil, alb))
  post <- post_haic_df %>%
    left_join(bl_biomarkers %>% select(patient_id, plr_bl0, pivka_bl0),
              by = "patient_id") %>%
    mutate(plt_n = suppressWarnings(as.numeric(plt)),
           lymph_n = suppressWarnings(as.numeric(lymph)),
           plr_x = plt_n / ifelse(is.na(lymph_n) | lymph_n == 0, NA_real_, lymph_n)) %>%
    transmute(patient_id, day = days_from_start, is_cycle = 0L,
              afp_chg = afp_chg_pct,
              plr_chg = (plr_x - plr_bl0) / pmax(plr_bl0, EPSILON) * 100,
              pivka_chg = (pivka - pivka_bl0) / pmax(pivka_bl0, EPSILON) * 100,
              albi_lv = tv_albi_johnson(tbil, alb))
  bind_rows(pre, post) %>%
    filter(!is.na(day)) %>%
    arrange(patient_id, day) %>%
    group_by(patient_id) %>%
    mutate(afp_f = tv_locf(afp_chg), plr_f = tv_locf(plr_chg),
           pivka_f = tv_locf(pivka_chg), cycles_cum = cumsum(is_cycle),
           albi_f = tv_locf(albi_lv)) %>%
    ungroup()
}

# Expand one arm (one row per clone) into monthly person-period rows.
tv_build_pp <- function(arm_df, meas_df, trig_day) {
  n_int <- pmax(1L, as.integer(ceiling(arm_df$os_m)))
  idx   <- rep(seq_len(nrow(arm_df)), n_int)
  k     <- sequence(n_int)
  pp    <- arm_df[idx, , drop = FALSE]
  pp$k     <- k
  pp$start <- k - 1
  pp$stop  <- pmin(k, pp$os_m)
  is_last  <- k == n_int[idx]
  pp$event_k  <- as.integer(is_last & pp$event == 1L)
  pp$uncens_k <- as.integer(!(is_last & pp$censored == 1L))
  pp$trig_now <- as.integer(trig_day[idx] / 30.44 <= pp$start)
  pp$tbin     <- cut(pp$start, TV_TBIN_BREAKS, right = FALSE)
  pp$tv_afp <- NA_real_; pp$tv_plr <- NA_real_; pp$tv_pivka <- NA_real_; pp$tv_albi <- NA_real_
  pp$has_meas <- 0L; pp$cycles_so_far <- 0L
  start_days <- pp$start * 30.44
  meas_split <- split(meas_df, meas_df$patient_id)
  pp_split   <- split(seq_len(nrow(pp)), pp$patient_id)
  for (pid in names(pp_split)) {
    m <- meas_split[[pid]]
    if (is.null(m) || nrow(m) == 0) next
    rows <- pp_split[[pid]]
    j <- findInterval(start_days[rows], m$day)     # last measurement at/before start
    has <- j > 0
    if (!any(has)) next
    r_has <- rows[has]; j_has <- j[has]
    pp$tv_afp[r_has]        <- m$afp_f[j_has]
    pp$tv_plr[r_has]        <- m$plr_f[j_has]
    pp$tv_pivka[r_has]      <- m$pivka_f[j_has]
    pp$cycles_so_far[r_has] <- m$cycles_cum[j_has]
    pp$has_meas[r_has]      <- 1L
    pp$tv_albi[r_has]       <- m$albi_f[j_has]
  }
  # asinh(% change / 100): symmetric, tames the heavy right tail of AFP/PIVKA rises
  pp$tv_afp   <- asinh(coalesce(pp$tv_afp,   0) / 100)
  pp$tv_plr   <- asinh(coalesce(pp$tv_plr,   0) / 100)
  pp$tv_pivka <- asinh(coalesce(pp$tv_pivka, 0) / 100)
  # ALBI level (not a change): baseline ALBI until the first follow-up albumin + bilirubin
  if ("albi_bl" %in% names(pp)) pp$tv_albi <- coalesce(pp$tv_albi, pp$albi_bl)
  rownames(pp) <- NULL
  pp
}

# Pooled logistic on person-period rows -> stabilised cumulative weight per row
# (product of numerator/denominator ratios over the intervals BEFORE this one).
tv_fit_pooled <- function(pp, covars) {
  n <- nrow(pp)
  if (n == 0 || all(pp$uncens_k == 1L) || all(pp$uncens_k == 0L))
    return(rep(1, n))
  avail <- covars[covars %in% names(pp)]
  for (v in avail) pp[[v]][is.na(pp[[v]])] <- median(pp[[v]], na.rm = TRUE)
  keep <- function(v) length(unique(pp[[v]])) > 1
  avail <- avail[sapply(avail, keep)]
  tv_terms <- c("tv_afp", "tv_plr", "tv_pivka", "has_meas", "trig_now", "cycles_so_far", "tv_albi")
  pp$tv_albi[is.na(pp$tv_albi)] <- median(pp$tv_albi, na.rm = TRUE)
  if (Sys.getenv("TTE_TV_NO_TRIG") == "1") tv_terms <- setdiff(tv_terms, "trig_now")   # diagnostic variant
  if (Sys.getenv("TTE_TV_NO_TVTERMS") == "1") tv_terms <- character(0)                 # diagnostic variant: baseline + time only
  tv_terms <- if (length(tv_terms)) tv_terms[sapply(tv_terms, keep)] else character(0)
  pp$tbin <- droplevels(pp$tbin)
  time_term <- if (nlevels(pp$tbin) > 1) "tbin" else NULL
  rhs_den <- paste(c(time_term, avail, tv_terms), collapse = " + ")
  rhs_num <- if (is.null(time_term)) "1" else "tbin"
  m_den <- tryCatch(
    suppressWarnings(glm(as.formula(paste("uncens_k ~", rhs_den)), data = pp,
                         family = binomial(link = "logit"))),
    error = function(e) NULL)
  m_num <- tryCatch(
    suppressWarnings(glm(as.formula(paste("uncens_k ~", rhs_num)), data = pp,
                         family = binomial(link = "logit"))),
    error = function(e) NULL)
  if (is.null(m_den) || is.null(m_num)) return(rep(1, n))
  p_den <- pmax(predict(m_den, type = "response"), TV_PROB_FLOOR)
  p_num <- pmax(predict(m_num, type = "response"), TV_PROB_FLOOR)
  lr  <- log(p_num) - log(p_den)
  grp <- cumsum(pp$k == 1L)                       # rows of one clone are contiguous, k ascending
  cum <- ave(lr, grp, FUN = cumsum)
  exp(cum - lr)                                   # cumulative through interval k-1
}

# Fixed-time censoring (early arm, day 14): P(uncensored | baseline), no time term.
tv_fit_fixed <- function(arm_df, covars) {
  n <- nrow(arm_df)
  unc <- 1L - arm_df$censored
  p_marg <- mean(unc)
  if (n == 0 || p_marg %in% c(0, 1)) return(rep(1, n))
  avail <- covars[covars %in% names(arm_df)]
  for (v in avail) arm_df[[v]][is.na(arm_df[[v]])] <- median(arm_df[[v]], na.rm = TRUE)
  avail <- avail[sapply(avail, function(v) length(unique(arm_df[[v]])) > 1)]
  arm_df$uncensored <- unc
  m <- tryCatch(
    suppressWarnings(glm(as.formula(paste("uncensored ~", paste(avail, collapse = " + "))),
                         data = arm_df, family = binomial(link = "logit"))),
    error = function(e) NULL)
  if (is.null(m)) return(rep(1, n))
  p_den <- pmax(predict(m, type = "response"), TV_PROB_FLOOR)
  w <- p_marg / p_den
  w[unc == 0L] <- 1                               # censored clones leave the risk set at day 14
  w
}

# Day-0 weights. A clone whose treatment on the day of the first HAIC already departs from its strategy is censored at
# time zero and contributes no follow-up. The clones that remain are weighted by the inverse probability, given
# baseline covariates, of being consistent with the strategy on day 0 (one logistic model per arm among all eligible
# patients, stabilised by the marginal proportion), so that they stand for every eligible patient. The weight
# multiplies the monthly censoring weight.  TTE_DAY0_WEIGHTS=0 drops these clones without re-weighting.
DAY0_WEIGHTS <- Sys.getenv("TTE_DAY0_WEIGHTS", "1") == "1"
tv_fit_day0 <- function(pool, covars) {         # pool: one row per eligible patient; kept = 1 if consistent on day 0
  if (!DAY0_WEIGHTS || all(pool$kept == 1L) || all(pool$kept == 0L)) return(rep(1, nrow(pool)))
  avail <- covars[covars %in% names(pool)]
  for (v in avail) pool[[v]][is.na(pool[[v]])] <- median(pool[[v]], na.rm = TRUE)
  avail <- avail[sapply(avail, function(v) length(unique(pool[[v]])) > 1)]
  m <- suppressWarnings(glm(reformulate(avail, "kept"), data = pool, family = binomial(link = "logit")))
  mean(pool$kept) / pmax(fitted(m), TV_PROB_FLOOR)
}

tv_truncate <- function(w, arm, q) {
  out <- w
  for (a in unique(arm)) {
    m <- arm == a
    out[m] <- pmin(w[m], quantile(w[m], q, na.rm = TRUE))
  }
  out
}

# Build the long (start, stop] dataset for both arms with stabilised weights.
#   dyn / early : clone frames (patient_id, os_m, event, censored, sw_iptw, ...)
#   trig_dyn / trig_early : trigger day (days; 9999 = never) per clone row
tv_build_long <- function(dyn, early, both_dynamic, covars, bl_cov, meas_df,
                          trig_dyn, trig_early) {
  pool_of <- function(a) {                       # all eligible patients of one arm, before day-0 clones are dropped
    a <- a[a$os_months > 0, ]
    p <- left_join(data.frame(patient_id = a$patient_id, kept = as.integer(a$os_m > 0)), bl_cov, by = "patient_id")
    p$w_day0 <- tv_fit_day0(p, covars)
    p
  }
  pool_dyn <- pool_of(dyn); pool_early <- pool_of(early)
  day0_of  <- function(pp, pool) pool$w_day0[match(pp$patient_id, pool$patient_id)]
  dyn$.trig   <- trig_dyn          # attach before row filtering so trigger days stay aligned
  early$.trig <- trig_early
  dyn   <- dyn[dyn$os_m > 0, , drop = FALSE]
  early <- early[early$os_m > 0, , drop = FALSE]
  trig_dyn   <- dyn$.trig
  trig_early <- early$.trig
  dyn   <- dyn   %>% left_join(bl_cov, by = "patient_id")
  early <- early %>% left_join(bl_cov, by = "patient_id")
  dyn_pp <- tv_build_pp(dyn, meas_df, trig_dyn)
  dyn_pp$w_raw <- tv_fit_pooled(dyn_pp, covars) * day0_of(dyn_pp, pool_dyn)
  if (both_dynamic) {
    early_pp <- tv_build_pp(early, meas_df, trig_early)
    early_pp$w_raw <- tv_fit_pooled(early_pp, covars) * day0_of(early_pp, pool_early)
  } else {
    early_pp <- early
    early_pp$k <- 1L; early_pp$start <- 0; early_pp$stop <- early_pp$os_m
    early_pp$event_k <- early_pp$event; early_pp$uncens_k <- 1L - early_pp$censored
    early_pp$trig_now <- 0L
    early_pp$w_raw <- tv_fit_fixed(early, covars) * day0_of(early_pp, pool_early)
  }
  cols <- c("patient_id", "arm", "k", "start", "stop", "event_k", "uncens_k",
            "os_m", "event", "censored", "sw_iptw", "w_raw", "trig_now")
  long <- bind_rows(dyn_pp[, cols], early_pp[, cols])
  long$sw <- tv_truncate(long$w_raw, long$arm, IPCW_TRUNCATION)
  long$A  <- as.integer(long$arm == "dynamic")
  list(long = long, dyn_pp = dyn_pp, early_pp = early_pp, pool_dyn = pool_dyn, pool_early = pool_early)
}

tv_cox <- function(long, wcol) {
  d <- long
  d$.w <- d[[wcol]]
  fit <- coxph(Surv(start, stop, event_k) ~ A, data = d, weights = .w,
               cluster = patient_id, robust = TRUE)
  s <- summary(fit)
  list(fit = fit,
       hr = exp(coef(fit)[["A"]]),
       ci = exp(confint(fit)["A", ]),
       p  = s$coefficients["A", "Pr(>|z|)"])
}

tv_cox_row <- function(long, wcol, label) {
  r <- tryCatch(tv_cox(long, wcol), error = function(e) NULL)
  if (is.null(r)) return(data.frame(analysis = label, HR = NA, CI_lo = NA, CI_hi = NA, P = NA))
  data.frame(analysis = label, HR = round(r$hr, 4), CI_lo = round(r$ci[1], 4),
             CI_hi = round(r$ci[2], 4), P = round(r$p, 4))
}

# Weighted KM from (start, stop] rows with interval weights; returns step function.
tv_km <- function(long_arm, wcol = "sw") {
  d <- long_arm
  d$.w <- d[[wcol]]
  fit <- survfit(Surv(start, stop, event_k) ~ 1, data = d, weights = .w)
  list(t_grid = c(0, fit$time), s_grid = c(1, fit$surv))
}

tv_rmst_from_curve <- function(t_grid, s_grid, tau) {
  m <- t_grid <= tau
  tr <- c(t_grid[m], tau); sr <- s_grid[m]
  sum(sr * diff(tr))
}

# Clone-level summary weight = weight carried in the clone's last interval.
tv_clone_weights <- function(long) {
  long %>% group_by(arm, patient_id) %>%
    slice_max(k, n = 1, with_ties = FALSE) %>% ungroup() %>%
    select(patient_id, arm, sw_tv = sw, w_raw_tv = w_raw)
}

# =============================================================================
# Drug-type deviation — only when cfg$strict_type
#   tI / tT : days from first HAIC to first ICI / first antiangiogenic (9999 = never)
#   want    : "I_only" (add ICI; no antiangiogenic before ICI or within conc_w days after it) or
#             "I_and_T" (add ICI + antiangiogenic, the two starts <= conc_w days apart)
#   arm     : "early" (start by day early_grace) or "dynamic" (start within dyn_grace days after the trigger)
# The clone is censored at the deviation day if still alive; deaths before it stay events.
# =============================================================================
strict_deviation <- function(tI, tT, g, trig, want, arm, early_grace, dyn_grace, conc_w) {
  n <- length(tI)
  dev <- rep(9999, n); why <- rep("Adherent", n)
  upd <- function(mask, day, lab) {
    hit <- !is.na(mask) & mask & day < dev
    dev[hit] <<- day[hit]; why[hit] <<- lab
  }
  if (want == "I_only") {
    s <- tI
    upd(tT < 9999 & tT <= tI + conc_w, tT, "Non-adherent: wrong add-on type")
    type_bad <- rep(FALSE, n)
  } else {
    s <- pmin(tI, tT)
    combo_ok <- tI < 9999 & tT < 9999 & abs(tI - tT) <= conc_w
    type_bad <- s < 9999 & !combo_ok
  }
  if (arm == "early") {
    upd(s > early_grace, rep(early_grace, n), "Non-adherent: not started by day 14")
    upd(s <= early_grace & type_bad, s + conc_w, "Non-adherent: wrong add-on type")
  } else {
    upd(trig == 0 & s < 9999, s, "Non-adherent: added without trigger")
    upd(trig == 1 & s < g, s, "Non-adherent: added before trigger")
    upd(trig == 1 & s > g + dyn_grace, g + dyn_grace, "Non-adherent: not added within grace")
    upd(trig == 1 & s >= g & s <= g + dyn_grace & type_bad, s + conc_w, "Non-adherent: wrong add-on type")
  }
  why[why == "Adherent"] <- ifelse(s[why == "Adherent"] < 9999, "Adherent: add-on as required", "Adherent: no add-on")
  list(dev = dev, why = why)
}
strict_arm <- function(pat, cfg, arm, dyn_grace) {
  dyn_want <- if (cfg$treatment_mode == "I_only") "I_only" else "I_and_T"
  want <- if (arm == "early" && !is.null(cfg$early_want)) cfg$early_want else dyn_want
  dv <- strict_deviation(pat$tI, pat$tT, pat$eff_trigger_day, pat$eff_triggered, want,
                         arm, EARLY_GRACE_DAYS, dyn_grace, CONC_WINDOW_DAYS)
  a <- pat
  a$arm <- if (arm == "early") "early_combo" else "dynamic"
  a$os_m <- a$os_months; a$event <- a$death_status
  cut_m <- dv$dev / 30.44
  hit <- dv$dev < 9999 & a$os_months > cut_m
  a$os_m[hit] <- cut_m[hit]; a$event[hit] <- 0L
  a$censored <- as.integer(hit)
  a$adherence <- dv$why
  a
}

# =============================================================================
# Main per-cohort pipeline
# =============================================================================

run_cohort <- function(cfg, baseline_all, longitudinal_all,
                       psm_dir, project_root_dir, ar_df) {

  out_dir <- file.path(base_out_dir, cfg$out_subdir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  disp_early <- if (!is.null(cfg$display_early)) cfg$display_early else DISPLAY_EARLY
  disp_dyn   <- if (!is.null(cfg$display_dyn))   cfg$display_dyn   else DISPLAY_DYN

  cat("\n\n")
  cat("######################################################################\n")
  cat(sprintf("## Cohort: %s\n", cfg$out_subdir))
  cat(sprintf("## %s\n", cfg$label))
  cat(sprintf("## treatment_mode=%s, AFP drop<%.1f%% (afp_chg_pct>%.1f), PLR>%.2f\n",
              cfg$treatment_mode, -cfg$afp_trigger_pct, cfg$afp_trigger_pct, cfg$plr_trigger))
  if (!is.na(cfg$sii_trigger))
    cat(sprintf("##   SII (PLT*NLR) > %.2f\n", cfg$sii_trigger))
  if (!is.na(cfg$nlr_trigger))
    cat(sprintf("##   NLR > %.2f\n", cfg$nlr_trigger))
  if (!is.na(cfg$pivka_trigger_pct))
    cat(sprintf("##   PIVKA drop<%.1f%% (pivka_chg_pct>%.1f)\n",
                -cfg$pivka_trigger_pct, cfg$pivka_trigger_pct))
  if (isTRUE(cfg$use_lymph_node))
    cat("##   Lymph-node metastasis (fires at cycle 3 if baseline LN=1)\n")
  cat(sprintf("## Output: %s\n", out_dir))
  cat("######################################################################\n")

  # ── Phase 0b: cohort selection ────────────────────────────────────────────
  cat("\n--- Phase 0b: cohort selection ---\n")

  # 对称双 dynamic 设计没有 early 对照组，无须 PSM 配对池：入组 = 全部一线
  # HAIC 起始者（剔除 before_haic / grey_zone）。早期即加药者不预先剔除，
  # 由两臂各自的人工删失处理 —— 按治疗行为筛人会引入选择偏倚。
  if (is.null(cfg$matched_ids_csv)) {
    drop_groups <- if (is.null(cfg$exclude_groups)) character(0) else cfg$exclude_groups
    cohort_ids <- unique(normalize_pid(
      baseline_all$patient_id[!(baseline_all$main_group %in% drop_groups)]
    ))
    cat(sprintf("  whole-pool cohort (excluded: %s): %d\n",
                paste(drop_groups, collapse = "/"), length(cohort_ids)))
    # TTE_POOL_FROM (default 2019-01-01): first HAIC on or after this date; "none" = no restriction
    pool_from <- Sys.getenv("TTE_POOL_FROM", "2019-01-01")
    if (pool_from != "none") {
      d0 <- as.Date(baseline_all$first_haic_date)
      keep <- normalize_pid(baseline_all$patient_id[!is.na(d0) & d0 >= as.Date(pool_from)])
      cohort_ids <- intersect(cohort_ids, keep)
      cat(sprintf("  restricted to first HAIC >= %s: %d\n", pool_from, length(cohort_ids)))
    }
    # ineligible patients supplied by the user, one patient_id per row (TTE_EXCLUDE_IDS=<csv>; optional)
    excl_file <- Sys.getenv("TTE_EXCLUDE_IDS", file.path(DATA_DIR, "tte_exclude_ids.csv"))
    if (file.exists(excl_file)) {
      ex_ids <- normalize_pid(read.csv(excl_file, stringsAsFactors = FALSE)$patient_id)
      cohort_ids <- setdiff(cohort_ids, ex_ids)
      cat(sprintf("  excluded by ID list (%d listed): %d remain\n", length(ex_ids), length(cohort_ids)))
    }
  } else {

  m_path <- file.path(psm_dir, cfg$matched_ids_csv)
  if (!file.exists(m_path)) stop("Matched IDs file not found: ", m_path)
  m_df <- read.csv(m_path, stringsAsFactors = FALSE)
  m_ids <- unique(normalize_pid(m_df$patient_id))

  # Concurrent patients: prefer baseline.main_group; fall back to analysis_ready
  if (is.null(cfg$concurrent_group) || is.na(cfg$concurrent_group)) {
    conc_ids <- character(0)          # 无同期对照组（两臂皆延迟的设计）
  } else if ("main_group" %in% names(baseline_all)) {
    conc_ids <- unique(normalize_pid(
      baseline_all$patient_id[baseline_all$main_group == cfg$concurrent_group]
    ))
  } else {
    conc_ids <- character(0)
  }
  if (length(conc_ids) == 0 && !is.null(ar_df)) {
    conc_ids <- unique(normalize_pid(
      ar_df$patient_id[ar_df$main_group == cfg$concurrent_group]
    ))
  }

  cohort_ids <- unique(c(m_ids, conc_ids))
  cat(sprintf("  matched cohort (%s): %d\n", cfg$matched_ids_csv, length(m_ids)))
  cat(sprintf("  %-25s : %d\n",
              if (is.null(cfg$concurrent_group)) "(none)" else cfg$concurrent_group,
              length(conc_ids)))
  cat(sprintf("  overlap: %d   union: %d\n",
              length(intersect(m_ids, conc_ids)), length(cohort_ids)))
  }

  out_ids_csv <- file.path(out_dir, sprintf("tte_cohort_%s_IT_ids.csv", cfg$out_subdir))
  write.csv(data.frame(patient_id = sort(cohort_ids)), out_ids_csv, row.names = FALSE)
  cat(sprintf("  Wrote %s\n", out_ids_csv))

  baseline     <- baseline_all     %>% filter(normalize_pid(patient_id) %in% cohort_ids)
  longitudinal <- longitudinal_all %>% filter(normalize_pid(patient_id) %in% cohort_ids)
  cat(sprintf("  baseline rows after filter: %d (unique pids: %d)\n",
              nrow(baseline), n_distinct(baseline$patient_id)))

  # ── Phase 1: Baseline feature engineering ─────────────────────────────────
  cat("\n--- Phase 1: Baseline feature engineering ---\n")
  bl <- baseline %>%
    mutate(
      os_months = os_days / 30.44,
      death_status = as.integer(death_status == 1 | tolower(death_status) == "yes"),
      immune_flag = as.integer(has_immunotherapy == 1 | tolower(has_immunotherapy) == "yes"),
      target_flag = as.integer(has_target_therapy == 1 | tolower(has_target_therapy) == "yes"),
      sex_binary = as.numeric(tolower(trimws(as.character(sex))) %in% c("\u7537", "male", "m")),
      log_afp_bl = log1p(pmax(afp, 0)),
      log_pivka_bl = log1p(pmax(pivka, 0)),
      afp_high = as.numeric(afp > 400),
      pivka_high = as.numeric(pivka > 8000),
      pvtt_grade = case_when(
        tolower(trimws(as.character(pvtt_classification))) %in% c("\u65e0", "absent", "none", "no") ~ 0L,
        tolower(trimws(as.character(pvtt_classification))) %in% c("vp1/2", "vp1", "vp2") ~ 1L,
        tolower(trimws(as.character(pvtt_classification))) %in% c("vp3/4", "vp3", "vp4") ~ 2L,
        TRUE ~ 0L
      ),
      pvtt_advanced = as.integer(pvtt_grade >= 2),
      hvtt_binary = as.numeric(tolower(trimws(as.character(hvtt))) %in% c("\u6709", "yes", "1")),
      ivc_ra_binary = as.numeric(tolower(trimws(as.character(ivc_or_ra_thrombus))) %in% c("\u6709", "yes", "1")),
      metastasis_binary = as.numeric(
        tolower(trimws(as.character(distant_metastasis))) %in% c("yes", "\u662f", "1")
      ),
      lymph_node_meta_binary = as.numeric(
        tolower(trimws(as.character(lymph_node_metastasis))) %in% c("yes", "\u662f", "1")
      ),
      tumor_count_enc = case_when(
        tolower(trimws(as.character(tumor_count_category))) %in% c("\u5355\u4e2a", "solitary", "single") ~ 0,
        tolower(trimws(as.character(tumor_count_category))) %in% c("2-3\u4e2a", "2-3") ~ 1,
        tolower(trimws(as.character(tumor_count_category))) %in% c("\u591a\u53d1", ">3", "multiple") ~ 2,
        TRUE ~ 1
      ),
      tumor_large = as.numeric(tumor_max_diameter_cm > 10),
      albi_bl = coalesce(albi_score_calculated, albi_score),
      albi_grade_enc = pmin(pmax(coalesce(albi_grade_calculated, albi_grade), 1), 3),
      ascites_score_enc = case_when(
        tolower(trimws(as.character(ascites))) %in% c("\u65e0", "absent", "none", "no") ~ 0,
        tolower(trimws(as.character(ascites))) %in% c("\u5c11\u91cf", "mild") ~ 1,
        tolower(trimws(as.character(ascites))) %in% c("\u4e2d-\u5927\u91cf", "moderate-severe", "moderate", "severe") ~ 2,
        TRUE ~ 0
      ),
      nlr_bl = nlr,
      plr_bl = plt / ifelse(lymph == 0, NA_real_, lymph),
      neut_bl = neut,
      lymph_bl = lymph
    ) %>%
    filter(os_months > 0, !is.na(death_status))

  # ── treatment_added & actual_treatment_day depend on config ───────────────
  bl <- bl %>% mutate(
    mono_bl = suppressWarnings(as.numeric(mono)),
    piv_bl = plt * mono_bl * neut / pmax(lymph, EPSILON),
    days_to_immune = suppressWarnings(as.numeric(days_haic_to_immune)),
    days_to_target = suppressWarnings(as.numeric(days_haic_to_target))
  )
  if (cfg$treatment_mode == "I_and_T") {
    bl$treatment_added <- as.integer(bl$immune_flag == 1 & bl$target_flag == 1)
    bl$actual_treatment_day <- ifelse(
      bl$treatment_added == 1,
      pmax(coalesce(bl$days_to_immune, 9999), coalesce(bl$days_to_target, 9999)),
      9999)
  } else if (cfg$treatment_mode == "I_only") {
    bl$treatment_added <- as.integer(bl$immune_flag == 1)
    bl$actual_treatment_day <- ifelse(
      bl$treatment_added == 1,
      coalesce(bl$days_to_immune, 9999),
      9999)
  } else if (cfg$treatment_mode == "deferred_I_vs_deferred_IT") {
    # 两臂的第一决策都是「加 ICI」，故 treatment_added / actual_treatment_day
    # 一律以 ICI 为准；两臂的差别由 add_type 承担。
    bl$treatment_added <- as.integer(bl$immune_flag == 1)
    bl$actual_treatment_day <- ifelse(bl$treatment_added == 1,
                                      coalesce(bl$days_to_immune, 9999), 9999)
    # 并用窗口锚定 ICI 起始日：加 ICI 后 CONC_WINDOW_DAYS 天内也启用抗血管
    # 药 -> 事实方案是 I+T；否则是 I 单药（此后再加抗血管不算违背策略）。
    bl$target_day  <- ifelse(bl$target_flag == 1,
                             coalesce(bl$days_to_target, 9999), 9999)
    bl$add_type <- ifelse(
      bl$treatment_added == 0, "none",
      ifelse(bl$target_day <= bl$actual_treatment_day + CONC_WINDOW_DAYS,
             "I_and_T", "I_only"))
    cat(sprintf("  add_type (%dd concurrency window): I_only=%d, I_and_T=%d, none=%d\n",
                CONC_WINDOW_DAYS, sum(bl$add_type == "I_only"),
                sum(bl$add_type == "I_and_T"), sum(bl$add_type == "none")))
  } else {
    stop("Unknown treatment_mode: ", cfg$treatment_mode)
  }
  if (isTRUE(cfg$strict_type)) {
    bl$tI <- ifelse(bl$immune_flag == 1, bl$days_to_immune, 9999)
    bl$tT <- ifelse(bl$target_flag == 1, bl$days_to_target, 9999)
    no_date <- is.na(bl$tI) | is.na(bl$tT)
    pre_t0  <- !no_date & (bl$tI < 0 | bl$tT < 0)
    cat(sprintf("  [strict] excluded: started ICI/antiangiogenic before first HAIC = %d; drug without start date = %d\n",
                sum(pre_t0), sum(no_date)))
    bl <- bl[!(no_date | pre_t0), , drop = FALSE]
  }

  n_eligible <- nrow(bl)
  cat(sprintf("  Eligible patients: %d\n", n_eligible))
  cat(sprintf("  treatment_added=1 (%s): %d, HAIC-only/partial: %d\n",
              cfg$treatment_mode, sum(bl$treatment_added),
              sum(bl$treatment_added == 0)))

  # ── Phase 1b: Pre-imputation baseline missingness (TARGET item 11) ────────
  # `baseline` is the raw cohort slice (read from HAIC_NO_TACE_4_TIDY_baseline.csv,
  # which is the pre-MICE source; the MICE-imputed file is produced separately by
  # upstream multiple imputation (sklearn IterativeImputer
  # with RandomForest base learners). We capture missingness here, BEFORE the
  # engine's median backstop in Phase 2, so the figure faithfully shows the
  # pre-imputation missingness pattern by treatment-received group.
  cat("\n--- Phase 1b: Baseline missingness (pre-imputation) ---\n")
  miss_vars <- c("age", "sex", "alt", "ast", "tbil", "alb", "inr",
                 "plt", "creatinine", "tumor_max_diameter_cm",
                 "pvtt_classification", "distant_metastasis",
                 "lymph_node_metastasis", "ascites", "afp", "pivka",
                 "albi_score", "neut", "lymph", "mono", "nlr", "plr")
  bl_tx_map <- bl %>%
    transmute(pid_n = normalize_pid(patient_id), treatment_added = treatment_added)
  baseline_with_tx <- baseline %>%
    mutate(pid_n = normalize_pid(patient_id)) %>%
    inner_join(bl_tx_map, by = "pid_n")
  is_blank <- function(x) {
    if (is.character(x)) is.na(x) | trimws(x) == "" else is.na(x)
  }
  miss_rows <- list()
  for (v in miss_vars) {
    if (!v %in% names(baseline_with_tx)) next
    vraw <- baseline_with_tx[[v]]
    miss <- is_blank(vraw)
    for (grp in list(
      list(label = "Overall",                          mask = rep(TRUE, nrow(baseline_with_tx))),
      list(label = "Received early add-on (factual)",  mask = baseline_with_tx$treatment_added == 1),
      list(label = "HAIC alone (factual)",             mask = baseline_with_tx$treatment_added == 0)
    )) {
      n_tot  <- sum(grp$mask)
      n_miss <- sum(miss & grp$mask)
      miss_rows[[length(miss_rows) + 1]] <- data.frame(
        variable    = v,
        group       = grp$label,
        n_total     = n_tot,
        n_missing   = n_miss,
        pct_missing = round(100 * n_miss / max(n_tot, 1), 3),
        stringsAsFactors = FALSE
      )
    }
  }
  miss_df <- bind_rows(miss_rows)
  write.csv(miss_df, file.path(out_dir, "R_missingness.csv"), row.names = FALSE)
  cat(sprintf("  Wrote R_missingness.csv (%d variable x group rows)\n", nrow(miss_df)))
  worst <- miss_df %>% filter(group == "Overall") %>% arrange(desc(pct_missing)) %>% head(5)
  cat("  Top-5 missingness (Overall):\n")
  for (i in seq_len(nrow(worst))) {
    cat(sprintf("    %-30s %6.2f%%  (%d/%d)\n",
                worst$variable[i], worst$pct_missing[i],
                worst$n_missing[i], worst$n_total[i]))
  }

  # ── Phase 2: Propensity score (IPTW sensitivity) ──────────────────────────
  cat("\n--- Phase 2: Propensity score (IPTW sensitivity) ---\n")
  ps_vars <- c("age", "sex_binary", "alt", "ast", "tbil", "alb", "inr", "plt",
               "creatinine", "tumor_max_diameter_cm", "tumor_large",
               "tumor_count_enc", "pvtt_grade", "hvtt_binary", "ivc_ra_binary",
               "metastasis_binary", "ascites_score_enc",
               "log_afp_bl", "afp_high", "log_pivka_bl", "pivka_high",
               "albi_bl", "albi_grade_enc", "neut_bl", "lymph_bl", "nlr_bl", "plr_bl",
               "mono_bl", "piv_bl")
  ps_vars <- ps_vars[ps_vars %in% names(bl)]
  for (v in ps_vars) bl[[v]][is.na(bl[[v]])] <- median(bl[[v]], na.rm = TRUE)
  # Calendar year of time zero (TTE_IPCW_YEAR, default 1): indicator variables, earliest year as reference, in the
  # censoring models of both arms but not in the (sensitivity-only) IPTW propensity score.
  year_cols <- character(0)
  if (Sys.getenv("TTE_IPCW_YEAR", "1") == "1") {
    t0_year <- as.integer(format(as.Date(bl$first_haic_date), "%Y"))
    if (anyNA(t0_year)) stop("TTE_IPCW_YEAR: ", sum(is.na(t0_year)), " missing first_haic_date")
    for (y in sort(unique(t0_year))[-1]) {
      bl[[paste0("t0_year_", y)]] <- as.integer(t0_year == y)
      year_cols <- c(year_cols, paste0("t0_year_", y))
    }
    cat(sprintf("  T0 calendar year: reference %d, %s\n", min(t0_year),
                paste(sprintf("%d=%d", as.integer(names(table(t0_year))), as.integer(table(t0_year))), collapse = ", ")))
  }

  ps_formula <- as.formula(paste("treatment_added ~", paste(ps_vars, collapse = " + ")))
  ps_model <- glm(ps_formula, data = bl, family = binomial(link = "logit"))
  bl$ps <- predict(ps_model, type = "response")
  bl$ps_clip <- pmin(pmax(bl$ps, 0.05), 0.95)
  p_t <- mean(bl$treatment_added)
  bl$sw_iptw <- ifelse(bl$treatment_added == 1, p_t / bl$ps_clip, (1 - p_t) / (1 - bl$ps_clip))
  cat(sprintf("  PS range: [%.3f, %.3f], mean SW=%.3f\n",
              min(bl$ps), max(bl$ps), mean(bl$sw_iptw)))

  # ── Phase 3: Longitudinal prep ────────────────────────────────────────────
  cat("\n--- Phase 3: Longitudinal data preparation ---\n")
  lon <- longitudinal %>%
    filter(str_detect(timepoint_type, "^pre_haic_\\d+$")) %>%
    mutate(
      haic_cycle = as.integer(str_extract(timepoint_type, "\\d+")),
      haic_date = as.Date(haic_date)
    )

  bl_merge <- bl %>% select(
    patient_id, first_haic_date,
    days_to_immune, days_to_target, treatment_added, actual_treatment_day,
    os_days, os_months, death_status, sw_iptw,
    albi_bl, nlr_bl, neut_bl, lymph_bl
  ) %>% mutate(first_haic_date = as.Date(first_haic_date))

  bl_biomarkers <- bl %>% select(patient_id) %>%
    mutate(
      afp_bl0 = bl$afp,
      nlr_bl0 = bl$nlr,
      lymph_bl0 = bl$lymph,
      pivka_bl0 = suppressWarnings(as.numeric(bl$pivka))
    )
  # plr_bl0 取自基线表，与 afp_bl0 / nlr_bl0 / lymph_bl0 同源，也与 RCS
  # `plr_change_pre_it = (plr_pre_it - plr_bl)/plr_bl` 的口径一致（切点由此导出）。
  # 原实现从 `haic_cycle == 1` 取值，但纵向表的基线行 timepoint_type 是
  # "baseline" 而非 "pre_haic_1"（全表 pre_haic_1 行数为 0），plr_bl0 恒为 NA，
  # 令 plr_chg_pct 整列失效。该列此前未被任何规则使用，故不影响既往结果。
  bl_biomarkers$plr_bl0 <- bl$plr_bl

  lon <- lon %>%
    inner_join(bl_merge, by = "patient_id", suffix = c("", "_bl")) %>%
    left_join(bl_biomarkers, by = "patient_id")
  for (nm in c("albi_score_calculated", "albi", "albi_score")) {
    if (!nm %in% names(lon)) lon[[nm]] <- NA_real_
  }
  lon <- lon %>% mutate(
    albi_t = suppressWarnings(as.numeric(dplyr::coalesce(
      .data[["albi_score_calculated"]], .data[["albi"]], .data[["albi_score"]]))),
    mono_t = suppressWarnings(as.numeric(mono)),
    days_from_start = as.integer(difftime(haic_date, first_haic_date, units = "days")),
    days_from_start = ifelse(is.na(days_from_start), 0L, days_from_start),
    plr_t = plt / ifelse(lymph == 0, NA_real_, lymph),
    piv_t = plt * mono_t * neut / pmax(lymph, EPSILON),
    sii_t = plt * suppressWarnings(as.numeric(nlr)),
    pivka_num = suppressWarnings(as.numeric(pivka)),
    afp_chg_pct = (afp - afp_bl0) / pmax(afp_bl0, EPSILON) * 100,
    nlr_chg_pct = (nlr - nlr_bl0) / pmax(nlr_bl0, EPSILON) * 100,
    plr_chg_pct = (plr_t - plr_bl0) / pmax(plr_bl0, EPSILON) * 100,
    lymph_chg_pct = (lymph - lymph_bl0) / pmax(lymph_bl0, EPSILON) * 100,
    pivka_chg_pct = (pivka_num - pivka_bl0) / pmax(pivka_bl0, EPSILON) * 100
  )
  cat(sprintf("  Longitudinal rows: %d, unique patients: %d\n",
              nrow(lon), n_distinct(lon$patient_id)))

  cat("  Loading post_haic data for Layer 2 AFP/PIVKA monitoring...\n")
  post_haic_df <- longitudinal %>%
    filter(timepoint_type == "post_haic") %>%
    inner_join(bl_merge %>% select(patient_id, first_haic_date),
               by = "patient_id") %>%
    left_join(bl_biomarkers %>% select(patient_id, afp_bl0), by = "patient_id") %>%
    mutate(
      haic_date = as.Date(haic_date),
      days_from_start = as.integer(difftime(haic_date, first_haic_date, units = "days")),
      days_from_start = ifelse(is.na(days_from_start), 0L, days_from_start),
      afp = suppressWarnings(as.numeric(afp)),
      pivka = suppressWarnings(as.numeric(pivka)),
      afp_chg_pct = (afp - afp_bl0) / pmax(afp_bl0, EPSILON) * 100
    ) %>% arrange(patient_id, days_from_start)
  cat(sprintf("  post_haic rows: %d, unique patients: %d\n",
              nrow(post_haic_df), n_distinct(post_haic_df$patient_id)))

  bl_afp_vec <- setNames(bl$afp, bl$patient_id)
  meta_vec   <- setNames(as.integer(bl$metastasis_binary == 1), bl$patient_id)
  ln_vec     <- if (isTRUE(cfg$use_lymph_node) &&
                    "lymph_node_meta_binary" %in% names(bl)) {
    setNames(as.integer(bl$lymph_node_meta_binary == 1), bl$patient_id)
  } else NULL
  cat(sprintf("  Baseline distant metastasis: %d / %d patients\n",
              sum(meta_vec == 1, na.rm = TRUE), length(meta_vec)))
  if (!is.null(ln_vec))
    cat(sprintf("  Baseline lymph-node metastasis: %d / %d patients\n",
                sum(ln_vec == 1, na.rm = TRUE), length(ln_vec)))

  # ── Phase 4: Trigger classification ───────────────────────────────────────
  cat("\n--- Phase 4: Classify under both strategies (IT_RULES_v5: AFP/PLR/PIVKA + meta + LN) ---\n")
  trig_tbl <- compute_tte_it_triggers(
    lon, post_haic_df, bl_afp_vec,
    afp_trigger_pct   = cfg$afp_trigger_pct,
    plr_trigger       = cfg$plr_trigger,
    albi_trigger      = cfg$albi_trigger,
    sii_trigger       = cfg$sii_trigger,
    nlr_trigger       = cfg$nlr_trigger,
    pivka_trigger_pct = cfg$pivka_trigger_pct,
    plr_chg_trigger_pct = if (is.null(cfg$plr_chg_trigger_pct)) NA_real_
                          else cfg$plr_chg_trigger_pct,
    metastasis_map    = meta_vec,
    lymph_node_map    = ln_vec
  )

  keep_cols <- c("patient_id", "os_months", "death_status", "sw_iptw",
                 "actual_treatment_day")
  if ("add_type" %in% names(bl)) keep_cols <- c(keep_cols, "add_type", "target_day")
  if (isTRUE(cfg$strict_type)) keep_cols <- c(keep_cols, "tI", "tT")
  pat_df <- bl %>%
    select(all_of(keep_cols)) %>%
    left_join(trig_tbl, by = "patient_id") %>%
    mutate(
      triggered = as.integer(!is.na(trigger_day)),
      trigger_stage = coalesce(trigger_stage, "never"),
      trigger_day_eff = ifelse(is.na(trigger_day), 9999L, trigger_day),
      eff_trigger_day = trigger_day_eff,
      eff_triggered = triggered
    )

  # 对称双 dynamic 设计：第二臂用它自己的 RCS HR=1.0 切点，故需第二张触发表。
  # 后果是同一患者两个克隆的触发日可以不同 —— 两个策略的差别因此既在
  # 「加什么」也在「何时被要求加」，估计量是两套完整决策算法的对比。
  if (identical(cfg$treatment_mode, "deferred_I_vs_deferred_IT")) {
    trig_tbl2 <- compute_tte_it_triggers(
      lon, post_haic_df, bl_afp_vec,
      afp_trigger_pct   = cfg$it_afp_trigger_pct,
      plr_trigger       = cfg$it_plr_trigger,
      albi_trigger      = NA_real_,
      sii_trigger       = NA_real_,
      nlr_trigger       = NA_real_,
      pivka_trigger_pct = cfg$it_pivka_trigger_pct,
      plr_chg_trigger_pct = if (is.null(cfg$it_plr_chg_trigger_pct)) NA_real_
                            else cfg$it_plr_chg_trigger_pct,
      metastasis_map    = meta_vec,
      lymph_node_map    = ln_vec
    ) %>% rename(trigger_day2 = trigger_day, trigger_stage2 = trigger_stage)
    pat_df <- pat_df %>%
      left_join(trig_tbl2, by = "patient_id") %>%
      mutate(
        eff_triggered2   = as.integer(!is.na(trigger_day2)),
        trigger_stage2   = coalesce(trigger_stage2, "never"),
        eff_trigger_day2 = ifelse(is.na(trigger_day2), 9999L, trigger_day2)
      )
    cat(sprintf("  Trigger (arm ICI, own rules):        %d / %d\n",
                sum(pat_df$eff_triggered == 1L), nrow(pat_df)))
    cat(sprintf("  Trigger (arm ICI+antiangio, own rules): %d / %d\n",
                sum(pat_df$eff_triggered2 == 1L), nrow(pat_df)))
    clone_discord_pct <- 100 * mean(pat_df$eff_trigger_day != pat_df$eff_trigger_day2)
    cat(sprintf("  同一患者两臂触发日不同的比例: %.1f%%\n", clone_discord_pct))
    # 这个比例只 cat() 到 stdout、不落 CSV，是正文引用过的唯一"只存在于日志"的
    # 统计量（manuscript §S11.9 ¶344）。落一份聚合小文件（不含 patient_id，
    # 只有 cohort 名和百分比）供 check_task17_numbers.py 核对，不依赖易被
    # 轮转/清理的运行日志。用 .json 而非 .csv 是因为 *.csv 被 PHI 安全网
    # gitignore（.gitignore:15），.json 不在忽略规则里，可以被 git 跟踪。
    writeLines(
      sprintf('{"cohort": "%s", "clone_trigger_day_discordance_pct": %.1f}',
              cfg$out_subdir, clone_discord_pct),
      file.path(out_dir, "R_clone_concordance.json")
    )
  }
  stage_counts <- table(pat_df$trigger_stage)
  cat("  Trigger stage breakdown:\n")
  for (s in sort(names(stage_counts)))
    cat(sprintf("    %-20s: %d\n", s, stage_counts[[s]]))
  cat(sprintf("  Total strategy-triggered: %d\n", sum(pat_df$eff_triggered == 1L)))
  cat(sprintf("  Never triggered:          %d\n", sum(pat_df$eff_triggered == 0L)))
  cat(sprintf("  Early add-on (<=14d):     %d\n", sum(pat_df$actual_treatment_day <= EARLY_GRACE_DAYS)))

  # ── Phase 5: CCW dataset ──────────────────────────────────────────────────
  cat("\n--- Phase 5: Clone-Censor dataset ---\n")

  if (identical(cfg$treatment_mode, "deferred_I_vs_deferred_IT")) {
  # 对称双 dynamic 设计。内部沿用 arm 名 "dynamic" / "early_combo"，是为了让
  # 下游全部相位（IPCW、Cox、RMST、ESS、诊断、km_*.csv 文件名）原样复用；
  # 此处两个名字的真实含义是：
  #   dynamic     = Biomarker-guided ICI                （触发规则 = cfg 主规则集）
  #   early_combo = Biomarker-guided ICI + antiangiogenic（触发规则 = cfg$it_* 规则集）
  # A = dynamic，故 HR<1 读作「ICI 单药优于 ICI+抗血管」。
  build_deferred_arm <- function(a, g, flag, want_type, arm_name) {
    a$arm <- arm_name; a$censored <- 0L
    a$os_m <- a$os_months; a$event <- a$death_status
    tI <- a$actual_treatment_day
    tT <- a$target_day
    c1 <- flag == 0 & tI < 9999                              # 未触发却加 ICI
    c2 <- flag == 1 & tI > (g + DYNAMIC_GRACE_DAYS)          # 触发后超窗未加
    c3 <- flag == 1 & tI < g                                 # 触发前抢先加
    ok <- !(c1 | c2 | c3) & tI < 9999                        # 时机依从且确已加药
    if (want_type == "I_only") {
      c4 <- ok & a$add_type == "I_and_T"                     # 多用了抗血管药
      d4 <- tT / 30.44                                       # 删失于偏离发生时刻
    } else {
      c4 <- ok & a$add_type == "I_only"                      # 该并用而未并用
      d4 <- (tI + CONC_WINDOW_DAYS) / 30.44                  # 删失于可判定时刻
    }
    cmask <- c1 | c2 | c3 | c4                               # 四类互斥
    cday  <- ifelse(c1 | c3, tI / 30.44,
             ifelse(c2, (g + DYNAMIC_GRACE_DAYS) / 30.44,
             ifelse(c4, d4, 9999)))
    hit <- cmask & a$os_months > cday
    a$os_m[hit] <- cday[hit]; a$event[hit] <- 0L
    a$censored[cmask] <- 1L
    # 供质控图使用的逐臂依从性明细。这里落盘的是删失判定本身的四类互斥依据，
    # 而不是事后重建 —— 下游图与估计量因此不可能对不上。
    a$arm_triggered   <- flag
    a$arm_trigger_day <- ifelse(g >= 9999, NA_real_, g)
    a$adherence <- ifelse(c1, "Non-adherent: added without trigger",
                   ifelse(c3, "Non-adherent: added before trigger",
                   ifelse(c2, "Non-adherent: not added within grace",
                   ifelse(c4, "Non-adherent: wrong add-on type",
                   ifelse(tI < 9999, "Adherent: add-on as triggered",
                          "Adherent: no trigger, no add-on")))))
    cat(sprintf("  [%s] 未触发却加药:%d  超窗未加:%d  触发前抢加:%d  方案类型不符:%d  依从:%d\n",
                arm_name, sum(c1), sum(c2), sum(c3), sum(c4), sum(!cmask)))
    a
  }
  dyn <- build_deferred_arm(pat_df, pat_df$eff_trigger_day, pat_df$eff_triggered,
                            "I_only", "dynamic")
  early <- build_deferred_arm(pat_df, pat_df$eff_trigger_day2, pat_df$eff_triggered2,
                              "I_and_T", "early_combo")

  adher_tbl <- rbind(
    dyn %>% transmute(
      patient_id, arm = "dynamic", arm_label = "Biomarker-guided ICI",
      adherence, arm_triggered, arm_trigger_day,
      trigger_stage = trigger_stage,
      actual_immune_day = ifelse(actual_treatment_day >= 9999, NA_real_,
                                 actual_treatment_day),
      target_day = ifelse(target_day >= 9999, NA_real_, target_day),
      add_type, os_months, death_status),
    early %>% transmute(
      patient_id, arm = "early_combo",
      arm_label = "Biomarker-guided ICI + antiangiogenic",
      adherence, arm_triggered, arm_trigger_day,
      trigger_stage = trigger_stage2,
      actual_immune_day = ifelse(actual_treatment_day >= 9999, NA_real_,
                                 actual_treatment_day),
      target_day = ifelse(target_day >= 9999, NA_real_, target_day),
      add_type, os_months, death_status))
  write.csv(adher_tbl, file.path(out_dir, "R_adherence_table.csv"), row.names = FALSE)
  cat(sprintf("  Wrote R_adherence_table.csv (%d rows = %d patients x 2 arms)\n",
              nrow(adher_tbl), nrow(dyn)))

  } else if (isTRUE(cfg$strict_type)) {
  early <- strict_arm(pat_df, cfg, "early", DYNAMIC_GRACE_DAYS)
  dyn   <- strict_arm(pat_df, cfg, "dynamic", DYNAMIC_GRACE_DAYS)
  for (a in list(dyn, early)) {
    cat(sprintf("  [strict %s] deviation reasons:\n", a$arm[1]))
    tb <- table(a$adherence)
    for (nm in names(tb)) cat(sprintf("    %-40s %5d\n", nm, tb[[nm]]))
    cat(sprintf("    alive at deviation (artificially censored): %d\n", sum(a$censored)))
  }
  adher <- bind_rows(dyn, early)
  adher$addon_day <- if (cfg$early_want == "I_only") adher$tI else
                       ifelse(adher$arm == "dynamic", adher$tI, pmin(adher$tI, adher$tT))

  } else {

  early <- pat_df %>% mutate(
    arm = "early_combo",
    non_compliant = actual_treatment_day > EARLY_GRACE_DAYS,
    censored = as.integer(non_compliant),
    os_m = os_months,
    event = death_status
  )
  art_censor_m <- EARLY_GRACE_DAYS / 30.44
  censor_needed <- early$non_compliant & early$os_months > art_censor_m
  early$os_m[censor_needed] <- art_censor_m
  early$event[censor_needed] <- 0

  dyn <- pat_df %>% mutate(
    arm = "dynamic",
    censored = 0L,
    os_m = os_months,
    event = death_status
  )
  dc_trig   <- dyn$eff_triggered == 1 & dyn$actual_treatment_day > (dyn$eff_trigger_day + DYNAMIC_GRACE_DAYS)
  dc_untrig <- dyn$eff_triggered == 0 & dyn$actual_treatment_day < 9999
  dc_early  <- dyn$eff_triggered == 1 & dyn$actual_treatment_day < dyn$eff_trigger_day
  dc_mask   <- dc_trig | dc_untrig | dc_early

  cd_trig   <- (dyn$eff_trigger_day + DYNAMIC_GRACE_DAYS) / 30.44
  cd_untrig <- dyn$actual_treatment_day / 30.44
  cd_early  <- dyn$actual_treatment_day / 30.44
  cd_dyn    <- ifelse(dc_trig,  cd_trig,
               ifelse(dc_early, cd_early,
               ifelse(dc_untrig, cd_untrig, 9999)))
  cn_dyn <- dc_mask & dyn$os_months > cd_dyn
  dyn$os_m[cn_dyn]  <- cd_dyn[cn_dyn]
  dyn$event[cn_dyn] <- 0
  dyn$censored[dc_mask] <- 1L

  cat(sprintf("  Case 1 (triggered, added too late >grace):    %d censored\n", sum(dc_trig)))
  cat(sprintf("  Case 2 (untriggered, but received add-on):    %d censored\n", sum(dc_untrig)))
  cat(sprintf("  Case 3 (triggered, added EARLY before trig):  %d censored\n", sum(dc_early)))

  dyn$adherence <- ifelse(dc_early,  "Non-adherent: added before trigger",
                   ifelse(dc_untrig, "Non-adherent: added without trigger",
                   ifelse(dc_trig,   "Non-adherent: not added within grace",
                   ifelse(dyn$actual_treatment_day < 9999, "Adherent: add-on as required", "Adherent: no add-on"))))
  early$adherence <- ifelse(early$non_compliant, "Non-adherent: not started by day 14", "Adherent: add-on as required")
  adher <- bind_rows(dyn %>% mutate(censored = as.integer(cn_dyn)), early %>% mutate(censored = as.integer(censor_needed)))
  adher$addon_day <- adher$actual_treatment_day
  }
  # one row per patient and arm; `censored` = alive on the deviation day (read by 04_tte_quality_figures.py)
  if (!identical(cfg$treatment_mode, "deferred_I_vs_deferred_IT"))
    write.csv(adher %>% left_join(bl %>% select(patient_id, treatment_added), by = "patient_id") %>%
                transmute(patient_id, arm, adherence, censored,
                          arm_triggered = ifelse(arm == "dynamic", eff_triggered, 0L),
                          arm_trigger_day = ifelse(arm == "dynamic" & eff_triggered == 1, eff_trigger_day, NA),
                          trigger_stage, addon_day, treatment_added),
              file.path(out_dir, "R_adherence_table.csv"), row.names = FALSE)

  clone_df <- bind_rows(
    dyn   %>% select(patient_id, arm, os_m, event, sw_iptw, censored),
    early %>% select(patient_id, arm, os_m, event, sw_iptw, censored)
  ) %>% filter(os_m > 0)

  for (a in c("dynamic", "early_combo")) {
    sub <- clone_df %>% filter(arm == a)
    disp <- if (a == "dynamic") disp_dyn else disp_early
    cat(sprintf("  %s [%s]: n=%d, events=%d, art_censored=%d, median_os=%.1fm\n",
                a, disp, nrow(sub), sum(sub$event),
                sum(sub$censored), median(sub$os_m)))
  }

  # ── Phase 6: IPCW weights ─────────────────────────────────────────────────
  cat("\n--- Phase 6: Stabilized IPCW weights ---\n")
  clone_df <- clone_df %>%
    left_join(bl %>% select(patient_id, all_of(c(ps_vars, year_cols))), by = "patient_id")

  pre3_data <- lon %>%
    filter(haic_cycle == 3) %>%
    distinct(patient_id, .keep_all = TRUE) %>%
    transmute(
      patient_id,
      nlr_pre3 = nlr, neut_pre3 = neut, lymph_pre3 = lymph, afp_pre3 = afp,
      mono_pre3 = mono_t, piv_pre3 = piv_t, albi_pre3 = albi_t,
      afp_chg_pre3 = afp_chg_pct, nlr_chg_pre3 = nlr_chg_pct,
      plr_pre3 = plr_t, plr_chg_pre3 = plr_chg_pct, lymph_chg_pre3 = lymph_chg_pct
    )
  clone_df <- clone_df %>% left_join(pre3_data, by = "patient_id")

  # pre-IT 协变量块（仅 TTE_IPCW_PREIT=1 时构建）：取 ICI 起始日当天或之前
  # 最后一次有化验的时点，比固定的 pre-HAIC-3 更贴近「加 ICI 还是加
  # ICI+抗血管」这个决策发生的时刻（关键子群覆盖 98% vs 88%）。
  # 从未用过 ICI 者 pre-IT 结构性不存在（非随机缺失），故同时给出
  # has_pre_it 指示变量，让删失模型吸收这一结构差异，而不是靠中位数回填
  # 假装这些值存在。missing-indicator 法的已知偏倚须写入局限性。
  preit_cols <- character(0)
  if (Sys.getenv("TTE_IPCW_PREIT") == "1") {
    bl_pi <- bl %>% transmute(
      patient_id,
      first_haic_date = as.Date(first_haic_date),
      it_day  = actual_treatment_day,
      afp_b   = afp, nlr_b = nlr_bl, plr_b = plr_bl, lymph_b = lymph_bl)
    pre_it_data <- longitudinal %>%
      mutate(haic_date = as.Date(haic_date)) %>%
      inner_join(bl_pi, by = "patient_id") %>%
      mutate(dfs = as.integer(difftime(haic_date, first_haic_date, units = "days")),
             plr_x = plt / ifelse(lymph == 0, NA_real_, lymph)) %>%
      filter(!is.na(dfs), it_day < 9999, dfs <= it_day,
             !is.na(neut) | !is.na(lymph) | !is.na(plt) | !is.na(afp)) %>%
      group_by(patient_id) %>% slice_max(dfs, n = 1, with_ties = FALSE) %>% ungroup() %>%
      transmute(
        patient_id,
        nlr_preit = suppressWarnings(as.numeric(nlr)),
        neut_preit = neut, lymph_preit = lymph, plt_preit = plt,
        afp_preit = suppressWarnings(as.numeric(afp)),
        plr_preit = plr_x,
        albi_preit = suppressWarnings(as.numeric(albi_score)),
        afp_chg_preit   = (suppressWarnings(as.numeric(afp)) - afp_b) / pmax(afp_b, EPSILON) * 100,
        nlr_chg_preit   = (suppressWarnings(as.numeric(nlr)) - nlr_b) / pmax(nlr_b, EPSILON) * 100,
        plr_chg_preit   = (plr_x - plr_b) / pmax(plr_b, EPSILON) * 100,
        lymph_chg_preit = (lymph - lymph_b) / pmax(lymph_b, EPSILON) * 100,
        has_pre_it = 1L)
    clone_df <- clone_df %>% left_join(pre_it_data, by = "patient_id") %>%
      mutate(has_pre_it = coalesce(has_pre_it, 0L))
    preit_cols <- setdiff(names(pre_it_data), "patient_id")
    cat(sprintf("  pre-IT block: %d patients covered (%.1f%% of clones)\n",
                nrow(pre_it_data), 100 * mean(clone_df$has_pre_it == 1L)))
  }

  # 删失模型协变量块。默认 = 仅基线（与现有三个 trial 逐位一致）。
  # TTE_IPCW_PRE3=1 时并入 pre-HAIC-3 变量：删失事件（尤其是「加 ICI 还是
  # 加 ICI+抗血管」这类触发时点的选择）由当时状态驱动，纯基线模型设定不足。
  # pre3 在全池覆盖 58%，在真正面临该决策的患者中覆盖 ~84%；缺失沿用
  # fit_stabilized_ipcw 的中位数回填，故两套口径应并列报告而非二选一。
  ipcw_vars <- ps_vars
  if (Sys.getenv("TTE_IPCW_MINIMAL") == "1") {
    ipcw_vars <- IPCW_VARS_MINIMAL[IPCW_VARS_MINIMAL %in% names(clone_df)]
    cat(sprintf("  IPCW covariates: MINIMAL set (%d of %d available)\n",
                length(ipcw_vars), length(IPCW_VARS_MINIMAL)))
  }
  if (Sys.getenv("TTE_IPCW_PRE3") == "1") {
    pre3_cols <- setdiff(names(pre3_data), "patient_id")
    ipcw_vars <- c(ps_vars, pre3_cols[pre3_cols %in% names(clone_df)])
    cat(sprintf("  IPCW covariates: baseline(%d) + pre3(%d)\n",
                length(ps_vars), length(ipcw_vars) - length(ps_vars)))
  } else if (length(preit_cols)) {
    ipcw_vars <- c(ps_vars, preit_cols[preit_cols %in% names(clone_df)])
    cat(sprintf("  IPCW covariates: baseline(%d) + pre-IT(%d)\n",
                length(ps_vars), length(ipcw_vars) - length(ps_vars)))
  }

  if (length(year_cols)) {
    ipcw_vars <- c(ipcw_vars, year_cols)
    cat(sprintf("  IPCW covariates: + T0 year dummies (%d)\n", length(year_cols)))
  }

  if (!TV_MODE) {
  mask_e <- clone_df$arm == "early_combo"
  clone_df$sw_ipcw <- NA_real_
  clone_df$sw_ipcw[mask_e] <- fit_stabilized_ipcw(
    clone_df[mask_e, ], "early_combo", ipcw_vars)

  mask_d <- clone_df$arm == "dynamic"
  dyn_ipcw_vars <- ipcw_vars
  clone_df$sw_ipcw[mask_d] <- fit_stabilized_ipcw(
    clone_df[mask_d, ], "dynamic", dyn_ipcw_vars)

  clone_df$sw <- clone_df$sw_ipcw
  for (a in c("dynamic", "early_combo")) {
    mask <- clone_df$arm == a
    p_trunc <- quantile(clone_df$sw[mask], IPCW_TRUNCATION)
    clone_df$sw[mask] <- pmin(clone_df$sw[mask], p_trunc)
  }
  clone_df$sw_iptw_ipcw <- clone_df$sw_iptw * clone_df$sw_ipcw
  for (a in c("dynamic", "early_combo")) {
    mask <- clone_df$arm == a
    p_trunc <- quantile(clone_df$sw_iptw_ipcw[mask], IPCW_TRUNCATION)
    clone_df$sw_iptw_ipcw[mask] <- pmin(clone_df$sw_iptw_ipcw[mask], p_trunc)
  }
  for (a in c("dynamic", "early_combo")) {
    sub <- clone_df[clone_df$arm == a, ]
    disp <- if (a == "dynamic") disp_dyn else disp_early
    cat(sprintf("  %s [%s]: IPCW-only mean=%.3f [%.3f, %.3f]; IPTW*IPCW mean=%.3f\n",
                a, disp, mean(sub$sw), min(sub$sw), max(sub$sw), mean(sub$sw_iptw_ipcw)))
  }

  # ── Phase 7: Cox + RMST ───────────────────────────────────────────────────
  cat("\n--- Phase 7: Weighted survival analysis ---\n")
  clone_df$A <- as.integer(clone_df$arm == "dynamic")

  cat("  Fitting weighted Cox model (survival::coxph, robust=TRUE)...\n")
  cox_fit <- coxph(Surv(os_m, event) ~ A, data = clone_df,
                   weights = sw, robust = TRUE)
  cox_summ <- summary(cox_fit)
  hr <- exp(coef(cox_fit)["A"])
  ci <- exp(confint(cox_fit)["A", ])
  pv <- cox_summ$coefficients["A", "Pr(>|z|)"]
  cat(sprintf("  HR (%s vs %s) = %.3f (%.3f-%.3f), P=%.4f\n",
              disp_dyn, disp_early, hr, ci[1], ci[2], pv))

  cat("  Testing PH assumption (cox.zph)...\n")
  ph_test <- tryCatch(cox.zph(cox_fit), error = function(e) NULL)
  ph_p <- NA_real_
  if (!is.null(ph_test)) {
    ph_p <- ph_test$table["A", "p"]
    cat(sprintf("  PH test (Schoenfeld): P = %.4f %s\n",
                ph_p,
                ifelse(ph_p < 0.05, "[WARNING: PH assumption may be violated]", "[OK]")))
    ph_test_result <- data.frame(
      variable = sprintf("A (%s vs %s)", disp_dyn, disp_early),
      chisq = ph_test$table["A", "chisq"],
      df = ph_test$table["A", "df"],
      p_value = ph_p,
      interpretation = ifelse(ph_p < 0.05, "PH assumption may be violated", "PH assumption holds")
    )
    write.csv(ph_test_result, file.path(out_dir, "R_cox_zph_test.csv"), row.names = FALSE)
  } else {
    cat("  PH test could not be computed\n")
  }

  cat("  Computing weighted RMST...\n")
  dyn_sub   <- clone_df %>% filter(arm == "dynamic")
  early_sub <- clone_df %>% filter(arm == "early_combo")

  rmst_results <- list()
  for (tau in RMST_TAUS) {
    r_dyn   <- weighted_rmst(dyn_sub$os_m,   dyn_sub$event,   dyn_sub$sw,   tau)
    r_early <- weighted_rmst(early_sub$os_m, early_sub$event, early_sub$sw, tau)
    delta   <- r_dyn$rmst - r_early$rmst

    unique_pids <- unique(clone_df$patient_id)
    n_pids <- length(unique_pids)
    boot_diffs <- numeric(N_BOOT)
    cat(sprintf("  Bootstrap (tau=%dm, N=%d, with IPCW re-estimation)...\n", tau, N_BOOT))

    for (b in seq_len(N_BOOT)) {
      boot_pids <- sample(unique_pids, n_pids, replace = TRUE)
      pid_counts <- as.data.frame(table(pid = boot_pids), stringsAsFactors = FALSE)
      dup_rows <- list()
      for (rr in seq_len(nrow(pid_counts))) {
        pid_val <- pid_counts$pid[rr]
        cnt <- pid_counts$Freq[rr]
        idx <- which(clone_df$patient_id == pid_val)
        dup_rows[[rr]] <- rep(idx, cnt)
      }
      boot_idx <- unlist(dup_rows)
      boot_df <- clone_df[boot_idx, ]
      boot_df <- boot_df[!is.na(boot_df$os_m) & boot_df$os_m > 0, ]

      for (a_boot in c("dynamic", "early_combo")) {
        mask_boot <- boot_df$arm == a_boot
        boot_arm  <- boot_df[mask_boot, ]
        boot_uncens <- 1L - boot_arm$censored
        p_uncens_boot <- mean(boot_uncens)
        if (p_uncens_boot == 1 || p_uncens_boot == 0 || nrow(boot_arm) < 20) {
          boot_df$sw[mask_boot] <- 1.0; next
        }
        boot_covars <- if (a_boot == "dynamic") dyn_ipcw_vars else ipcw_vars
        boot_avail  <- boot_covars[boot_covars %in% names(boot_arm)]
        boot_arm$uncensored <- boot_uncens
        for (vv in boot_avail)
          boot_arm[[vv]][is.na(boot_arm[[vv]])] <- median(boot_arm[[vv]], na.rm = TRUE)
        fml_boot <- tryCatch(
          as.formula(paste("uncensored ~", paste(boot_avail, collapse = " + "))),
          error = function(e) NULL)
        if (is.null(fml_boot)) { boot_df$sw[mask_boot] <- 1.0; next }
        m_boot <- tryCatch(
          glm(fml_boot, data = boot_arm, family = binomial(link = "logit")),
          error = function(e) NULL, warning = function(w) NULL)
        if (is.null(m_boot)) { boot_df$sw[mask_boot] <- 1.0; next }
        p_d_boot <- predict(m_boot, type = "response")
        p_d_boot <- pmin(pmax(p_d_boot, 0.05), 0.95)
        sw_boot <- p_uncens_boot / p_d_boot
        pt_boot <- quantile(sw_boot, IPCW_TRUNCATION)
        sw_boot <- pmin(sw_boot, pt_boot)
        boot_df$sw[mask_boot] <- sw_boot
      }

      bd <- boot_df[boot_df$arm == "dynamic", ]
      be <- boot_df[boot_df$arm == "early_combo", ]
      if (nrow(bd) < 10 || nrow(be) < 10) { boot_diffs[b] <- NA; next }
      rd <- tryCatch(weighted_rmst(bd$os_m, bd$event, bd$sw, tau)$rmst, error = function(e) NA)
      re <- tryCatch(weighted_rmst(be$os_m, be$event, be$sw, tau)$rmst, error = function(e) NA)
      boot_diffs[b] <- rd - re
    }
    boot_diffs <- boot_diffs[!is.na(boot_diffs)]
    ci_lo <- quantile(boot_diffs, 0.025)
    ci_hi <- quantile(boot_diffs, 0.975)
    p_boot <- 2 * min(mean(boot_diffs <= 0), mean(boot_diffs >= 0))

    rmst_results[[as.character(tau)]] <- list(
      rmst_dyn = r_dyn$rmst, rmst_early = r_early$rmst,
      delta = delta, ci_lo = ci_lo, ci_hi = ci_hi, p = p_boot
    )
    cat(sprintf("  tau=%dm: %s=%.2fm, %s=%.2fm, delta=%+.2fm (95%%CI %+.2f,%+.2f), P=%.4f\n",
                tau, disp_dyn, r_dyn$rmst,
                disp_early, r_early$rmst, delta, ci_lo, ci_hi, p_boot))
  }

  km_dyn   <- weighted_rmst(dyn_sub$os_m,   dyn_sub$event,   dyn_sub$sw,   max(RMST_TAUS) + 6)
  km_early <- weighted_rmst(early_sub$os_m, early_sub$event, early_sub$sw, max(RMST_TAUS) + 6)
  write.csv(data.frame(time = km_dyn$t_grid, surv = km_dyn$s_grid),
            file.path(out_dir, "km_dynamic.csv"), row.names = FALSE)
  write.csv(data.frame(time = km_early$t_grid, surv = km_early$s_grid),
            file.path(out_dir, "km_early_combo.csv"), row.names = FALSE)
  } else {
  # ── Phase 6/7 (TV mode): pooled-logistic IPCW + counting-process Cox ──────
  cat("  [TV] time-varying IPCW: pooled logistic (dynamic arm), fixed-time logistic (early arm)\n")
  both_dyn <- identical(cfg$treatment_mode, "deferred_I_vs_deferred_IT")
  # drug-type adherence can censor early-arm clones after day 14, so that arm also uses the monthly pooled model
  early_pooled <- both_dyn || isTRUE(cfg$strict_type)
  meas_df  <- tv_build_meas(lon, post_haic_df, bl_biomarkers)
  bl_cov   <- bl %>% select(patient_id, all_of(ipcw_vars))
  trig_d   <- dyn$eff_trigger_day
  trig_e   <- if (both_dyn) early$eff_trigger_day2 else rep(9999, nrow(early))
  tvb      <- tv_build_long(dyn, early, early_pooled, ipcw_vars, bl_cov, meas_df, trig_d, trig_e)
  long_df  <- tvb$long
  dyn_pp_full   <- tvb$dyn_pp
  early_pp_full <- tvb$early_pp
  # everything needed to re-estimate the censoring weights in a bootstrap sample (read by 10_laboratory_safety.R)
  saveRDS(list(dyn_pp = dyn_pp_full, early_pp = early_pp_full, pool_dyn = tvb$pool_dyn, pool_early = tvb$pool_early,
               ipcw_vars = ipcw_vars, early_pooled = early_pooled, truncation = IPCW_TRUNCATION,
               prob_floor = TV_PROB_FLOOR, day0 = DAY0_WEIGHTS, fit_pooled = tv_fit_pooled, fit_fixed = tv_fit_fixed,
               fit_day0 = tv_fit_day0),
          file.path(out_dir, "tv_pp_full.rds"))
  for (a in c("dyn", "early")) {
    p0 <- tvb[[paste0("pool_", a)]]; w0 <- p0$w_day0[p0$kept == 1L]
    cat(sprintf("  [TV] day 0, %s arm: %d of %d eligible patients consistent with the strategy; weight mean=%.2f max=%.2f, ESS=%.0f\n",
                a, length(w0), nrow(p0), mean(w0), max(w0), sum(w0)^2 / sum(w0^2)))
  }
  cat(sprintf("  [TV] person-period rows: dynamic=%d (clones %d), early=%d (clones %d)\n",
              nrow(dyn_pp_full), n_distinct(dyn_pp_full$patient_id),
              nrow(early_pp_full), n_distinct(early_pp_full$patient_id)))
  cw <- tv_clone_weights(long_df)
  clone_df <- clone_df %>% left_join(cw, by = c("patient_id", "arm"))
  clone_df$sw_ipcw <- clone_df$w_raw_tv
  clone_df$sw      <- clone_df$sw_tv
  clone_df$sw_iptw_ipcw <- clone_df$sw_iptw * clone_df$sw_ipcw
  for (a in c("dynamic", "early_combo")) {
    mask <- clone_df$arm == a
    p_trunc <- quantile(clone_df$sw_iptw_ipcw[mask], IPCW_TRUNCATION, na.rm = TRUE)
    clone_df$sw_iptw_ipcw[mask] <- pmin(clone_df$sw_iptw_ipcw[mask], p_trunc)
  }
  long_df$sw_ii <- tv_truncate(long_df$w_raw * long_df$sw_iptw, long_df$arm, IPCW_TRUNCATION)
  for (a in c("dynamic", "early_combo")) {
    sub <- long_df[long_df$arm == a, ]
    disp <- if (a == "dynamic") disp_dyn else disp_early
    cat(sprintf("  %s [%s]: interval weights mean=%.3f [%.3f, %.3f]; clone-end weight mean=%.3f\n",
                a, disp, mean(sub$sw), min(sub$sw), max(sub$sw),
                mean(clone_df$sw[clone_df$arm == a], na.rm = TRUE)))
  }
  tv_by_time <- long_df %>%
    mutate(tbin = cut(start, TV_TBIN_BREAKS, right = FALSE)) %>%
    group_by(arm, tbin) %>%
    summarise(n_rows = n(), n_clones = n_distinct(patient_id),
              n_censor_events = sum(uncens_k == 0L),
              mean_w = mean(sw), median_w = median(sw),
              p99_w = as.numeric(quantile(sw, 0.99)), max_w = max(sw),
              .groups = "drop")
  write.csv(tv_by_time, file.path(out_dir, "R_IPCW_tv_by_time.csv"), row.names = FALSE)
  write.csv(long_df %>% select(patient_id, arm, k, start, stop, event_k, uncens_k,
                               trig_now, w_raw, sw),
            file.path(out_dir, "R_person_period.csv"), row.names = FALSE)

  cat("\n--- Phase 7 (TV): Weighted survival analysis ---\n")
  clone_df$A <- as.integer(clone_df$arm == "dynamic")
  cat("  Fitting weighted Cox (counting process, cluster = patient_id, robust SE)...\n")
  cx <- tv_cox(long_df, "sw")
  cox_fit <- cx$fit; hr <- cx$hr; ci <- cx$ci; pv <- cx$p
  cat(sprintf("  HR (%s vs %s) = %.3f (%.3f-%.3f), P=%.4f\n",
              disp_dyn, disp_early, hr, ci[1], ci[2], pv))
  ph_test <- tryCatch(cox.zph(cox_fit), error = function(e) NULL)
  ph_p <- NA_real_
  if (!is.null(ph_test)) {
    ph_p <- ph_test$table["A", "p"]
    cat(sprintf("  PH test (Schoenfeld): P = %.4f %s\n", ph_p,
                ifelse(ph_p < 0.05, "[WARNING: PH assumption may be violated]", "[OK]")))
    write.csv(data.frame(
      variable = sprintf("A (%s vs %s)", disp_dyn, disp_early),
      chisq = ph_test$table["A", "chisq"], df = ph_test$table["A", "df"], p_value = ph_p,
      interpretation = ifelse(ph_p < 0.05, "PH assumption may be violated", "PH assumption holds")),
      file.path(out_dir, "R_cox_zph_test.csv"), row.names = FALSE)
  } else {
    cat("  PH test could not be computed\n")
  }

  dyn_sub   <- clone_df %>% filter(arm == "dynamic")
  early_sub <- clone_df %>% filter(arm == "early_combo")
  km_dyn   <- tv_km(long_df[long_df$arm == "dynamic", ])
  km_early <- tv_km(long_df[long_df$arm == "early_combo", ])
  write.csv(data.frame(time = km_dyn$t_grid, surv = km_dyn$s_grid),
            file.path(out_dir, "km_dynamic.csv"), row.names = FALSE)
  write.csv(data.frame(time = km_early$t_grid, surv = km_early$s_grid),
            file.path(out_dir, "km_early_combo.csv"), row.names = FALSE)

  cat(sprintf("  Bootstrap (N=%d, patient-level, weights re-estimated per replicate, all tau)...\n", N_BOOT))
  idx_d <- split(seq_len(nrow(dyn_pp_full)),   dyn_pp_full$patient_id)
  idx_e <- split(seq_len(nrow(early_pp_full)), early_pp_full$patient_id)
  pool_dyn <- tvb$pool_dyn; pool_early <- tvb$pool_early     # all eligible patients, same order in both arms
  stopifnot(identical(pool_dyn$patient_id, pool_early$patient_id))
  boot_day0 <- function(rows, pool, bi) tv_fit_day0(pool[bi, ], ipcw_vars)[match(rows$patient_id, pool$patient_id[bi])]
  n_pids <- nrow(pool_dyn)
  boot_mat <- matrix(NA_real_, N_BOOT, length(RMST_TAUS))
  for (b in seq_len(N_BOOT)) {
    bi <- sample(n_pids, n_pids, replace = TRUE); boot_pids <- pool_dyn$patient_id[bi]
    bd <- dyn_pp_full[unlist(idx_d[boot_pids], use.names = FALSE), , drop = FALSE]
    be <- early_pp_full[unlist(idx_e[boot_pids], use.names = FALSE), , drop = FALSE]
    if (nrow(bd) < 10 || nrow(be) < 10) next
    bd$w_raw <- tv_fit_pooled(bd, ipcw_vars) * boot_day0(bd, pool_dyn, bi)
    be$w_raw <- (if (early_pooled) tv_fit_pooled(be, ipcw_vars) else tv_fit_fixed(be, ipcw_vars)) *
                boot_day0(be, pool_early, bi)
    bd$sw <- pmin(bd$w_raw, quantile(bd$w_raw, IPCW_TRUNCATION))
    be$sw <- pmin(be$w_raw, quantile(be$w_raw, IPCW_TRUNCATION))
    kd <- tryCatch(tv_km(bd), error = function(e) NULL)
    ke <- tryCatch(tv_km(be), error = function(e) NULL)
    if (is.null(kd) || is.null(ke)) next
    for (ti in seq_along(RMST_TAUS)) {
      boot_mat[b, ti] <- tv_rmst_from_curve(kd$t_grid, kd$s_grid, RMST_TAUS[ti]) -
                         tv_rmst_from_curve(ke$t_grid, ke$s_grid, RMST_TAUS[ti])
    }
    if (b %% 100 == 0) cat(sprintf("    replicate %d / %d\n", b, N_BOOT))
  }
  rmst_results <- list()
  for (ti in seq_along(RMST_TAUS)) {
    tau <- RMST_TAUS[ti]
    r_dyn   <- tv_rmst_from_curve(km_dyn$t_grid,   km_dyn$s_grid,   tau)
    r_early <- tv_rmst_from_curve(km_early$t_grid, km_early$s_grid, tau)
    bdiff <- boot_mat[, ti]; bdiff <- bdiff[!is.na(bdiff)]
    ci_lo <- quantile(bdiff, 0.025); ci_hi <- quantile(bdiff, 0.975)
    p_boot <- 2 * min(mean(bdiff <= 0), mean(bdiff >= 0))
    rmst_results[[as.character(tau)]] <- list(
      rmst_dyn = r_dyn, rmst_early = r_early, delta = r_dyn - r_early,
      ci_lo = ci_lo, ci_hi = ci_hi, p = p_boot, boot_mean = mean(bdiff), n_boot_ok = length(bdiff))
    cat(sprintf("  tau=%dm: %s=%.2fm, %s=%.2fm, delta=%+.2fm (95%%CI %+.2f,%+.2f), P=%.4f [boot mean %+.2f]\n",
                tau, disp_dyn, r_dyn, disp_early, r_early, r_dyn - r_early, ci_lo, ci_hi, p_boot, mean(bdiff)))
  }
  }  # end TV_MODE branch

  # ── Phase 8: Diagnostics ──────────────────────────────────────────────────
  cat("\n--- Phase 8: Diagnostics ---\n")
  treated <- bl$treatment_added == 1
  smd_before <- numeric(length(ps_vars))
  smd_after  <- numeric(length(ps_vars))
  for (i in seq_along(ps_vars)) {
    v <- ps_vars[i]; x <- bl[[v]]; tr <- as.integer(treated)
    smd_before[i] <- tryCatch({
      col_w_smd(x, treat = tr, weights = NULL, std = TRUE, abs = FALSE)
    }, error = function(e) {
      pool_sd <- sqrt((var(x[treated]) + var(x[!treated])) / 2)
      if (pool_sd < 1e-10) 0 else (mean(x[treated]) - mean(x[!treated])) / pool_sd
    })
    smd_after[i] <- tryCatch({
      col_w_smd(x, treat = tr, weights = bl$sw_iptw, std = TRUE, abs = FALSE)
    }, error = function(e) {
      w_t <- bl$sw_iptw[treated]; w_c <- bl$sw_iptw[!treated]
      x_t <- x[treated]; x_c <- x[!treated]
      wm_t <- weighted.mean(x_t, w_t); wm_c <- weighted.mean(x_c, w_c)
      wv_t <- sum(w_t * (x_t - wm_t)^2) / sum(w_t)
      wv_c <- sum(w_c * (x_c - wm_c)^2) / sum(w_c)
      pool_sd_w <- sqrt((wv_t + wv_c) / 2)
      if (pool_sd_w < 1e-10) 0 else (wm_t - wm_c) / pool_sd_w
    })
  }
  smd_table <- data.frame(
    variable = ps_vars,
    SMD_unadjusted = round(smd_before, 4),
    SMD_after_IPTW = round(smd_after, 4)
  )
  write.csv(smd_table, file.path(out_dir, "R_eTable5_SMD.csv"), row.names = FALSE)

  ess_dyn   <- sum(dyn_sub$sw)^2   / sum(dyn_sub$sw^2)
  ess_early <- sum(early_sub$sw)^2 / sum(early_sub$sw^2)
  cat(sprintf("  ESS: %s=%.0f, %s=%.0f\n",
              disp_dyn, ess_dyn, disp_early, ess_early))
  cat(sprintf("  |SMD|>0.1 before: %d, after IPTW: %d\n",
              sum(abs(smd_before) > 0.1), sum(abs(smd_after) > 0.1)))

  # ── Phase 8b: IPCW stability & ESS diagnostics ────────────────────────────
  cat("\n--- Phase 8b: IPCW stability & ESS diagnostics ---\n")
  ipcw_summ <- clone_df %>%
    group_by(arm) %>%
    summarise(
      n          = n(),
      mean_w     = mean(sw, na.rm = TRUE),
      sd_w       = sd(sw,   na.rm = TRUE),
      cv         = sd_w / mean_w,
      min_w      = min(sw,  na.rm = TRUE),
      median_w   = median(sw, na.rm = TRUE),
      p95        = as.numeric(quantile(sw, 0.95, na.rm = TRUE)),
      p99        = as.numeric(quantile(sw, 0.99, na.rm = TRUE)),
      max_w      = max(sw,  na.rm = TRUE),
      pct_gt_10  = mean(sw > 10,  na.rm = TRUE) * 100,
      pct_gt_20  = mean(sw > 20,  na.rm = TRUE) * 100,
      ESS        = sum(sw, na.rm = TRUE)^2 / sum(sw^2, na.rm = TRUE),
      ESS_ratio  = ESS / n,
      uncens_rate = mean(censored == 0),
      .groups    = "drop"
    )
  ess_status <- function(r) ifelse(r > 0.80, "good",
                              ifelse(r > 0.50, "acceptable",
                                ifelse(r > 0.30, "WARNING", "SEVERE")))
  ipcw_summ$ESS_status <- ess_status(ipcw_summ$ESS_ratio)
  write.csv(ipcw_summ, file.path(out_dir, "R_IPCW_diagnostics.csv"), row.names = FALSE)

  wt_quants <- clone_df %>%
    group_by(arm) %>%
    summarise(
      p01 = as.numeric(quantile(sw, 0.01, na.rm = TRUE)),
      p05 = as.numeric(quantile(sw, 0.05, na.rm = TRUE)),
      p25 = as.numeric(quantile(sw, 0.25, na.rm = TRUE)),
      p50 = as.numeric(quantile(sw, 0.50, na.rm = TRUE)),
      p75 = as.numeric(quantile(sw, 0.75, na.rm = TRUE)),
      p95 = as.numeric(quantile(sw, 0.95, na.rm = TRUE)),
      p99 = as.numeric(quantile(sw, 0.99, na.rm = TRUE)),
      p995= as.numeric(quantile(sw, 0.995, na.rm = TRUE)),
      .groups = "drop"
    )
  write.csv(wt_quants, file.path(out_dir, "R_IPCW_weight_quantiles.csv"), row.names = FALSE)

  time_grid <- seq(0, max(clone_df$os_m, na.rm = TRUE), length.out = 40)
  ess_time_rows <- list()
  for (a in unique(clone_df$arm)) {
    for (t in time_grid) {
      sub_w <- clone_df$sw[clone_df$arm == a & clone_df$os_m >= t]
      sub_w <- sub_w[!is.na(sub_w)]
      ess_t <- if (length(sub_w) > 0) sum(sub_w)^2 / sum(sub_w^2) else NA_real_
      n_t   <- length(sub_w)
      ess_time_rows[[length(ess_time_rows) + 1]] <- data.frame(
        arm = a, t = t, n_at_risk = n_t, ESS_at_t = ess_t,
        ESS_ratio_at_t = ifelse(n_t > 0, ess_t / n_t, NA_real_)
      )
    }
  }
  ess_time_df <- bind_rows(ess_time_rows)
  if (TV_MODE) {
    ess_time_rows <- list()
    for (a in unique(long_df$arm)) {
      for (t in time_grid) {
        m <- long_df$arm == a & (if (t <= 0) long_df$k == 1L else (long_df$start < t & long_df$stop >= t))
        sub_w <- long_df$sw[m]; sub_w <- sub_w[!is.na(sub_w)]
        ess_t <- if (length(sub_w) > 0) sum(sub_w)^2 / sum(sub_w^2) else NA_real_
        n_t <- length(sub_w)
        ess_time_rows[[length(ess_time_rows) + 1]] <- data.frame(
          arm = a, t = t, n_at_risk = n_t, ESS_at_t = ess_t,
          ESS_ratio_at_t = ifelse(n_t > 0, ess_t / n_t, NA_real_))
      }
    }
    ess_time_df <- bind_rows(ess_time_rows)
  }
  write.csv(ess_time_df, file.path(out_dir, "R_IPCW_time_varying_ESS.csv"), row.names = FALSE)

  cens_curve_rows <- list()
  for (a in unique(clone_df$arm)) {
    sub_a <- clone_df[clone_df$arm == a, ]; n_a <- nrow(sub_a)
    for (t in time_grid) {
      cens_by_t <- sum(sub_a$censored == 1 & sub_a$os_m <= t)
      cens_curve_rows[[length(cens_curve_rows) + 1]] <- data.frame(
        arm = a, t = t, n_censored_by_t = cens_by_t,
        cum_cens_prop = cens_by_t / n_a
      )
    }
  }
  write.csv(bind_rows(cens_curve_rows), file.path(out_dir, "R_IPCW_censoring_curve.csv"), row.names = FALSE)

  red_rows <- list()
  for (i in seq_len(nrow(ipcw_summ))) {
    r <- ipcw_summ[i, ]; flags <- character(0)
    if (abs(r$mean_w - 1.0) > 0.10) flags <- c(flags, sprintf("mean(sw)=%.2f deviates from 1.0", r$mean_w))
    if (r$max_w > 50)               flags <- c(flags, sprintf("max=%.1f (>50)", r$max_w))
    if (r$p99 > 20)                 flags <- c(flags, sprintf("p99=%.1f (>20)", r$p99))
    if (r$cv > 1.0)                 flags <- c(flags, sprintf("CV=%.2f (>1.0)", r$cv))
    if (r$pct_gt_10 > 1)            flags <- c(flags, sprintf("%.2f%% weights >10", r$pct_gt_10))
    if (r$ESS_ratio < 0.30)         flags <- c(flags, sprintf("ESS/N=%.2f SEVERE", r$ESS_ratio))
    else if (r$ESS_ratio < 0.50)    flags <- c(flags, sprintf("ESS/N=%.2f WARNING", r$ESS_ratio))
    red_rows[[i]] <- data.frame(
      arm = r$arm, n_flags = length(flags),
      flags = if (length(flags)) paste(flags, collapse = " | ") else "None",
      stringsAsFactors = FALSE
    )
  }
  write.csv(bind_rows(red_rows), file.path(out_dir, "R_IPCW_red_flags.csv"), row.names = FALSE)

  # ── Phase 9: Sensitivity analyses ─────────────────────────────────────────
  cat("\n--- Phase 9: Sensitivity analyses ---\n")

  run_sens_cox <- function(clone_data, trunc_pct, label) {
    cd <- clone_data
    cd$sw_s <- cd$sw_ipcw
    for (a in c("dynamic", "early_combo")) {
      mask <- cd$arm == a
      p_t <- quantile(cd$sw_s[mask], trunc_pct)
      cd$sw_s[mask] <- pmin(cd$sw_s[mask], p_t)
    }
    cd$A <- as.integer(cd$arm == "dynamic")
    cd <- cd[cd$os_m > 0, ]
    fit <- tryCatch(
      coxph(Surv(os_m, event) ~ A, data = cd, weights = sw_s, robust = TRUE),
      error = function(e) NULL)
    if (is.null(fit)) return(data.frame(analysis=label, HR=NA, CI_lo=NA, CI_hi=NA, P=NA))
    s <- summary(fit)
    data.frame(
      analysis = label,
      HR = round(exp(coef(fit)["A"]), 4),
      CI_lo = round(exp(confint(fit)["A", 1]), 4),
      CI_hi = round(exp(confint(fit)["A", 2]), 4),
      P = round(s$coefficients["A", "Pr(>|z|)"], 4)
    )
  }

  run_grace_sens <- function(bl_data, lon_data, post_data, bl_afp_v,
                              ps_vars_list, grace_d, label,
                              meta_v = NULL, ln_v = NULL) {
    keep_cols <- intersect(
      c("patient_id", "haic_cycle", "days_from_start", "afp_chg_pct",
        "plr_t", "sii_t", "nlr", "pivka_chg_pct", "plr_chg_pct"),
      names(lon_data)
    )
    lon_slim <- lon_data[, keep_cols, drop = FALSE]
    post_slim <- if (!is.null(post_data) && nrow(post_data) > 0) {
      post_keep <- intersect(
        c("patient_id", "days_from_start", "afp", "afp_chg_pct", "pivka"),
        names(post_data)
      )
      post_data[, post_keep, drop = FALSE]
    } else NULL
    trig_t <- compute_tte_it_triggers(
      lon_slim, post_slim, bl_afp_v,
      afp_trigger_pct   = cfg$afp_trigger_pct,
      plr_trigger       = cfg$plr_trigger,
      sii_trigger       = cfg$sii_trigger,
      nlr_trigger       = cfg$nlr_trigger,
      pivka_trigger_pct = cfg$pivka_trigger_pct,
      plr_chg_trigger_pct = if (is.null(cfg$plr_chg_trigger_pct)) NA_real_
                            else cfg$plr_chg_trigger_pct,
      metastasis_map    = meta_v,
      lymph_node_map    = ln_v
    )
    pat_tmp <- bl_data %>%
      select(patient_id, os_months, death_status, sw_iptw, actual_treatment_day, any_of(c("tI", "tT"))) %>%
      left_join(trig_t, by = "patient_id") %>%
      mutate(
        triggered = as.integer(!is.na(trigger_day)),
        trigger_stage = coalesce(trigger_stage, "never"),
        eff_trigger_day = ifelse(is.na(trigger_day), 9999L, trigger_day),
        eff_triggered = triggered
      )

    if (isTRUE(cfg$strict_type)) {
      early_s <- strict_arm(pat_tmp, cfg, "early", grace_d)
      dyn_s   <- strict_arm(pat_tmp, cfg, "dynamic", grace_d)
      if (TV_MODE) {
        bl_cov_g <- bl_data %>% select(patient_id, all_of(ps_vars_list))
        lg <- tv_build_long(dyn_s, early_s, TRUE, ps_vars_list, bl_cov_g, meas_df,
                            dyn_s$eff_trigger_day, rep(9999, nrow(early_s)))$long
        return(tv_cox_row(lg, "sw", label))
      }
      stop("TTE_STRICT_TYPE grace sensitivity is implemented for TV mode only")
    }
    early_s <- pat_tmp %>% mutate(
      arm = "early_combo",
      nc = actual_treatment_day > EARLY_GRACE_DAYS,
      censored = as.integer(nc), os_m = os_months, event = death_status)
    cm <- EARLY_GRACE_DAYS / 30.44
    cn <- early_s$nc & early_s$os_months > cm
    early_s$os_m[cn] <- cm; early_s$event[cn] <- 0

    dyn_s <- pat_tmp %>% mutate(
      arm = "dynamic", censored = 0L, os_m = os_months, event = death_status)
    dc1 <- dyn_s$eff_triggered == 1 & dyn_s$actual_treatment_day > (dyn_s$eff_trigger_day + grace_d)
    dc3 <- dyn_s$eff_triggered == 0 & dyn_s$actual_treatment_day < 9999
    dc2 <- dyn_s$eff_triggered == 1 & dyn_s$actual_treatment_day < dyn_s$eff_trigger_day
    dc  <- dc1 | dc3 | dc2
    cd1 <- (dyn_s$eff_trigger_day + grace_d) / 30.44
    cd3 <- dyn_s$actual_treatment_day / 30.44
    cd2 <- dyn_s$actual_treatment_day / 30.44
    cd_d <- ifelse(dc1, cd1, ifelse(dc2, cd2, ifelse(dc3, cd3, 9999)))
    cn_d <- dc & dyn_s$os_months > cd_d
    dyn_s$os_m[cn_d] <- cd_d[cn_d]; dyn_s$event[cn_d] <- 0; dyn_s$censored[dc] <- 1L

    if (TV_MODE) {
      bl_cov_g <- bl_data %>% select(patient_id, all_of(ps_vars_list))
      lg <- tv_build_long(dyn_s, early_s, FALSE, ps_vars_list, bl_cov_g, meas_df,
                          dyn_s$eff_trigger_day, rep(9999, nrow(early_s)))$long
      return(tv_cox_row(lg, "sw", label))
    }
    cd_all <- bind_rows(
      dyn_s   %>% select(patient_id, arm, os_m, event, sw_iptw, censored),
      early_s %>% select(patient_id, arm, os_m, event, sw_iptw, censored)
    ) %>% filter(os_m > 0)

    cd_all <- cd_all %>% left_join(bl_data %>% select(patient_id, all_of(ps_vars_list)), by = "patient_id")
    cd_all$sw_ipcw_s <- NA_real_
    for (a in c("dynamic", "early_combo")) {
      mask <- cd_all$arm == a
      cd_all$sw_ipcw_s[mask] <- fit_stabilized_ipcw(cd_all[mask, ], a, ps_vars_list)
    }
    cd_all$sw_s <- cd_all$sw_ipcw_s
    for (a in c("dynamic", "early_combo")) {
      mask <- cd_all$arm == a
      pt <- quantile(cd_all$sw_s[mask], IPCW_TRUNCATION, na.rm = TRUE)
      cd_all$sw_s[mask] <- pmin(cd_all$sw_s[mask], pt)
    }
    cd_all$A <- as.integer(cd_all$arm == "dynamic")
    cd_all <- cd_all[cd_all$os_m > 0, ]
    fit <- tryCatch(
      coxph(Surv(os_m, event) ~ A, data = cd_all, weights = sw_s, robust = TRUE),
      error = function(e) NULL)
    if (is.null(fit)) return(data.frame(analysis=label, HR=NA, CI_lo=NA, CI_hi=NA, P=NA))
    s <- summary(fit)
    data.frame(
      analysis = label,
      HR = round(exp(coef(fit)["A"]), 4),
      CI_lo = round(exp(confint(fit)["A", 1]), 4),
      CI_hi = round(exp(confint(fit)["A", 2]), 4),
      P = round(s$coefficients["A", "Pr(>|z|)"], 4)
    )
  }

  sens_rows <- list()
  e_val    <- compute_evalue(hr)
  e_val_lo <- if (!is.na(ci[1]) && ci[1] > 1) compute_evalue(ci[1]) else 1.0
  sens_rows[[1]] <- data.frame(
    analysis = sprintf("Primary (trunc=%.0fth pctl)", IPCW_TRUNCATION * 100),
    HR = round(hr, 4), CI_lo = round(ci[1], 4), CI_hi = round(ci[2], 4),
    P = round(pv, 4), E_value = round(e_val, 2), E_value_CI = round(e_val_lo, 2))
  if (TV_MODE) {
    long_df$sw_95  <- tv_truncate(long_df$w_raw, long_df$arm, 0.95)
    long_df$sw_995 <- tv_truncate(long_df$w_raw, long_df$arm, 0.995)
    long_df$one    <- 1
    cat("  [TV] truncation / unweighted / IPTW x IPCW on person-period rows...\n")
    sens_rows[[2]] <- tv_cox_row(long_df, "sw_95",  "Truncation: 95th pctl")
    sens_rows[[3]] <- tv_cox_row(long_df, "sw_995", "Truncation: 99.5th pctl")
    sens_rows[[4]] <- tv_cox_row(long_df, "one",    "Unweighted (no IPCW)")
    sens_rows[[5]] <- tv_cox_row(long_df, "sw_ii",  "IPTW x IPCW (non-standard for CCW)")
    sens_rows[[4]]$E_value <- NA; sens_rows[[4]]$E_value_CI <- NA
    sens_rows[[5]]$E_value <- NA; sens_rows[[5]]$E_value_CI <- NA
  } else {
  cat("  Truncation 95th...\n")
  sens_rows[[2]] <- run_sens_cox(clone_df, 0.95,  "Truncation: 95th pctl")
  cat("  Truncation 99.5th...\n")
  sens_rows[[3]] <- run_sens_cox(clone_df, 0.995, "Truncation: 99.5th pctl")

  cat("  Unweighted...\n")
  cox_uw <- coxph(Surv(os_m, event) ~ A, data = clone_df[clone_df$os_m > 0, ])
  s_uw <- summary(cox_uw)
  sens_rows[[4]] <- data.frame(
    analysis = "Unweighted (no IPCW)",
    HR = round(exp(coef(cox_uw)["A"]), 4),
    CI_lo = round(exp(confint(cox_uw)["A", 1]), 4),
    CI_hi = round(exp(confint(cox_uw)["A", 2]), 4),
    P = round(s_uw$coefficients["A", "Pr(>|z|)"], 4),
    E_value = NA, E_value_CI = NA)

  cat("  IPTW x IPCW...\n")
  cox_ii <- coxph(Surv(os_m, event) ~ A, data = clone_df[clone_df$os_m > 0, ],
                  weights = sw_iptw_ipcw, robust = TRUE)
  s_ii <- summary(cox_ii)
  sens_rows[[5]] <- data.frame(
    analysis = "IPTW x IPCW (non-standard for CCW)",
    HR = round(exp(coef(cox_ii)["A"]), 4),
    CI_lo = round(exp(confint(cox_ii)["A", 1]), 4),
    CI_hi = round(exp(confint(cox_ii)["A", 2]), 4),
    P = round(s_ii$coefficients["A", "Pr(>|z|)"], 4),
    E_value = NA, E_value_CI = NA)

  }  # end !TV_MODE sensitivity branch

  # 宽限期敏感性只对「biomarker-guided vs 同期联合」的设计有意义：run_grace_sens
  # 用标准 early/dynamic 构造重建两臂，会造出一个「同期联合」对照臂。对称双
  # dynamic 设计（Cohort D）没有这种臂——其 early_combo 槽位装的是第二个
  # biomarker-guided 臂——故该分析对其无定义，跳过而非产出无效数字。
  if (identical(cfg$treatment_mode, "deferred_I_vs_deferred_IT")) {
    cat("  Grace-period sensitivity: 不适用于对称双 dynamic 设计，已跳过\n")
  } else {
    idx <- 6
    for (gd_info in list(c(90, "90 days"), c(120, "120 days"), c(240, "240 days"))) {
      gd <- as.integer(gd_info[1]); glabel <- gd_info[2]
      cat(sprintf("  Grace period: %s...\n", glabel))
      r <- run_grace_sens(bl, lon, post_haic_df, bl_afp_vec, ipcw_vars, gd,
                          paste("Grace period:", glabel),
                          meta_v = meta_vec, ln_v = ln_vec)
      r$E_value <- NA; r$E_value_CI <- NA
      sens_rows[[idx]] <- r; idx <- idx + 1
    }
  }

  sens_df <- bind_rows(sens_rows)
  write.csv(sens_df, file.path(out_dir, "R_Table4_sensitivity.csv"), row.names = FALSE)
  cat("  Sensitivity results:\n"); print(sens_df)

  # ── Phase 10: Save main results, RMST, clone, risk, baseline ──────────────
  cat("\n--- Phase 10: Saving results for visualization ---\n")

  main_res <- data.frame(
    HR = hr, HR_lo = ci[1], HR_hi = ci[2], HR_p = pv,
    E_value = e_val, E_value_CI = e_val_lo,
    n_eligible = n_eligible,
    n_dyn = nrow(dyn_sub), n_early = nrow(early_sub),
    events_dyn = sum(dyn_sub$event), events_early = sum(early_sub$event),
    censored_dyn = sum(dyn_sub$censored), censored_early = sum(early_sub$censored),
    median_dyn = median(dyn_sub$os_m), median_early = median(early_sub$os_m),
    ess_dyn = ess_dyn, ess_early = ess_early,
    ph_test_p = ph_p
  )
  write.csv(main_res, file.path(out_dir, "R_main_results.csv"), row.names = FALSE)

  rmst_df <- do.call(rbind, lapply(names(rmst_results), function(tau) {
    r <- rmst_results[[tau]]
    data.frame(tau = as.integer(tau),
               rmst_dyn = round(r$rmst_dyn, 3), rmst_early = round(r$rmst_early, 3),
               delta = round(r$delta, 3), ci_lo = round(r$ci_lo, 3),
               ci_hi = round(r$ci_hi, 3), p = round(r$p, 4),
               boot_mean = if (is.null(r$boot_mean)) NA_real_ else round(r$boot_mean, 3))
  }))
  write.csv(rmst_df, file.path(out_dir, "R_Table3_RMST.csv"), row.names = FALSE)

  write.csv(
    clone_df %>% select(patient_id, arm, os_m, event, sw, sw_ipcw, sw_iptw, sw_iptw_ipcw, censored),
    file.path(out_dir, "R_clone_dataset.csv"), row.names = FALSE)

  write.csv(pat_df %>% select(patient_id, trigger_day, trigger_stage, eff_triggered),
            file.path(out_dir, "R_trigger_table.csv"), row.names = FALSE)

  risk_data <- list()
  for (a in c("dynamic", "early_combo")) {
    sub <- clone_df[clone_df$arm == a, ]
    risk_times <- c(0, 6, 12, 18, 24, 30, 36)
    counts <- sapply(risk_times, function(tp) sum(sub$os_m >= tp))
    risk_data[[a]] <- data.frame(time = risk_times, n_at_risk = counts, arm = a)
  }
  write.csv(bind_rows(risk_data), file.path(out_dir, "R_risk_table.csv"), row.names = FALSE)

  bl_table_vars <- list(
    c("age", "Age (years)", "continuous"),
    c("sex_binary", "Male sex", "binary"),
    c("alt", "ALT (U/L)", "continuous"),
    c("ast", "AST (U/L)", "continuous"),
    c("tbil", "Total bilirubin", "continuous"),
    c("alb", "Albumin (g/L)", "continuous"),
    c("inr", "INR", "continuous"),
    c("plt", "Platelet count", "continuous"),
    c("creatinine", "Creatinine", "continuous"),
    c("tumor_max_diameter_cm", "Max tumor size (cm)", "continuous"),
    c("tumor_large", "Tumor >10 cm", "binary"),
    c("pvtt_grade", "PVTT grade (0-2)", "continuous"),
    c("pvtt_advanced", "PVTT Vp3/4", "binary"),
    c("hvtt_binary", "HVTT present", "binary"),
    c("ivc_ra_binary", "IVC/RA thrombus", "binary"),
    c("metastasis_binary", "Extrahepatic metastasis", "binary"),
    c("lymph_node_meta_binary", "Lymph node metastasis", "binary"),
    c("ascites_score_enc", "Ascites score (0-2)", "continuous"),
    c("log_afp_bl", "log(AFP+1)", "continuous"),
    c("afp_high", "AFP >400 ng/mL", "binary"),
    c("log_pivka_bl", "log(PIVKA+1)", "continuous"),
    c("pivka_high", "PIVKA >8000", "binary"),
    c("albi_bl", "ALBI score", "continuous"),
    c("albi_grade_enc", "ALBI grade", "continuous"),
    c("neut_bl", "Neutrophil count", "continuous"),
    c("lymph_bl", "Lymphocyte count", "continuous"),
    c("nlr_bl", "NLR", "continuous"),
    c("plr_bl", "PLR", "continuous"),
    c("piv_bl", "PIV (baseline)", "continuous"),
    c("mono_bl", "Monocyte count (baseline)", "continuous")
  )
  bl_rows <- lapply(bl_table_vars, function(info) {
    v <- info[1]; label <- info[2]; vtype <- info[3]
    if (!v %in% names(bl)) return(NULL)
    x_t <- bl[[v]][treated]; x_c <- bl[[v]][!treated]
    if (vtype == "continuous") {
      t_str <- sprintf("%.1f +/- %.1f", mean(x_t, na.rm = TRUE), sd(x_t, na.rm = TRUE))
      c_str <- sprintf("%.1f +/- %.1f", mean(x_c, na.rm = TRUE), sd(x_c, na.rm = TRUE))
    } else {
      t_str <- sprintf("%.0f (%.1f%%)", sum(x_t, na.rm = TRUE), mean(x_t, na.rm = TRUE) * 100)
      c_str <- sprintf("%.0f (%.1f%%)", sum(x_c, na.rm = TRUE), mean(x_c, na.rm = TRUE) * 100)
    }
    smd_b <- smd_before[match(v, ps_vars)]
    smd_a <- smd_after[match(v, ps_vars)]
    data.frame(Variable = label,
               treatment_added = t_str, HAIC_only = c_str,
               SMD_unadjusted = round(abs(smd_b), 3),
               SMD_after_IPTW = round(abs(smd_a), 3))
  })
  write.csv(bind_rows(bl_rows), file.path(out_dir, "R_Table2_baseline.csv"), row.names = FALSE)

  # ── Phase 10b: Follow-up summary (TARGET item 10) ─────────────────────────
  # Per-arm: end-of-FU reasons (death / artificial CCW censor / admin censor),
  # median FU + IQR + max + person-time. Plus reverse-Kaplan-Meier curves for
  # potential follow-up (event-flipped: censoring is the "event").
  cat("\n--- Phase 10b: Follow-up summary ---\n")
  fu_rows <- list()
  for (a_name in c("dynamic", "early_combo")) {
    sub <- clone_df %>% filter(arm == a_name)
    sub <- sub[!is.na(sub$os_m) & sub$os_m > 0, ]
    n_total      <- nrow(sub)
    n_events     <- sum(sub$event == 1)
    n_art_censor <- sum(sub$censored == 1 & sub$event == 0)
    n_admin      <- sum(sub$censored == 0 & sub$event == 0)
    qs <- as.numeric(quantile(sub$os_m, c(0.25, 0.5, 0.75), na.rm = TRUE))
    fu_rows[[length(fu_rows) + 1]] <- data.frame(
      arm                  = a_name,
      arm_label            = if (a_name == "dynamic") disp_dyn else disp_early,
      n_total              = n_total,
      n_events             = n_events,
      n_artificial_censor  = n_art_censor,
      n_admin_censor       = n_admin,
      median_fu_months     = round(qs[2], 2),
      iqr_lo_months        = round(qs[1], 2),
      iqr_hi_months        = round(qs[3], 2),
      max_fu_months        = round(max(sub$os_m, na.rm = TRUE), 2),
      person_months        = round(sum(sub$os_m, na.rm = TRUE), 1),
      stringsAsFactors = FALSE
    )
  }
  fu_df <- bind_rows(fu_rows)
  write.csv(fu_df, file.path(out_dir, "R_followup_summary.csv"), row.names = FALSE)
  for (i in seq_len(nrow(fu_df))) {
    cat(sprintf("  %s: median FU=%.1fmo (IQR %.1f-%.1f), events=%d, art-censor=%d, admin=%d\n",
                fu_df$arm_label[i], fu_df$median_fu_months[i],
                fu_df$iqr_lo_months[i], fu_df$iqr_hi_months[i],
                fu_df$n_events[i], fu_df$n_artificial_censor[i], fu_df$n_admin_censor[i]))
  }

  rev_km_rows <- list()
  for (a_name in c("dynamic", "early_combo")) {
    sub <- clone_df %>% filter(arm == a_name, !is.na(os_m), os_m > 0)
    rev_event <- 1L - sub$event
    fit_rev <- tryCatch(
      survfit(Surv(sub$os_m, rev_event) ~ 1),
      error = function(e) NULL
    )
    if (!is.null(fit_rev)) {
      rev_km_rows[[length(rev_km_rows) + 1]] <- data.frame(
        arm  = a_name,
        time = c(0, fit_rev$time),
        surv = c(1.0, fit_rev$surv),
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rev_km_rows)) {
    write.csv(bind_rows(rev_km_rows),
              file.path(out_dir, "R_followup_reverse_km.csv"), row.names = FALSE)
  }

  cat(sprintf("\n[%s] DONE — HR=%.3f (%.3f-%.3f), P=%.4f, ESS(%s)=%.0f, ESS(%s)=%.0f\n",
              cfg$out_subdir, hr, ci[1], ci[2], pv,
              disp_dyn, ess_dyn, disp_early, ess_early))
}

# =============================================================================
# Driver: load data once, run both cohorts
# =============================================================================

cat("======================================================================\n")
cat(sprintf("TTE IT-Rules across %d cohort(s) (Biomarker-guided vs Early arm)\n",
            length(CONFIGS)))
cat("======================================================================\n")
cat(sprintf("data_dir     : %s\n", data_dir))
cat(sprintf("project_root : %s\n", project_root))
cat(sprintf("base output  : %s\n", base_out_dir))

baseline_all     <- read.csv(file.path(data_dir, "HAIC_NO_TACE_4_TIDY_baseline.csv"),
                             stringsAsFactors = FALSE, check.names = FALSE)
longitudinal_all <- read.csv(file.path(data_dir, "HAIC_NO_TACE_4_TIDY_longitudinal.csv"),
                             stringsAsFactors = FALSE, check.names = FALSE)
if (!"days_haic_to_immune_y" %in% names(baseline_all) &&
     "days_haic_to_immune" %in% names(baseline_all)) {
  baseline_all$days_haic_to_immune_y <- baseline_all$days_haic_to_immune
}
if (!"albi_score_calculated" %in% names(baseline_all))
  baseline_all$albi_score_calculated <- baseline_all$albi_score
if (!"albi_grade_calculated" %in% names(baseline_all))
  baseline_all$albi_grade_calculated <- baseline_all$albi_grade
cat(sprintf("Baseline: %d patients, %d cols\n", nrow(baseline_all), ncol(baseline_all)))
cat(sprintf("Longitudinal: %d rows, %d cols\n", nrow(longitudinal_all), ncol(longitudinal_all)))

psm_dir <- PSM_MATCHED_IDS_DIR   # matched IDs from 01_survival_comparison/01_propensity_score_matching.R
cat(sprintf("PSM dir      : %s\n", psm_dir))

ar_path <- file.path(DATA_DIR, "analysis_ready.csv")
ar_df <- if (file.exists(ar_path)) {
  cat(sprintf("analysis_ready: %s\n", ar_path))
  read.csv(ar_path, stringsAsFactors = FALSE, check.names = FALSE)
} else {
  cat("analysis_ready.csv not found — will rely on baseline.main_group\n")
  NULL
}

for (cfg_name in names(CONFIGS)) {
  cfg <- CONFIGS[[cfg_name]]
  set.seed(RANDOM_SEED)
  run_cohort(cfg, baseline_all, longitudinal_all, psm_dir, project_root, ar_df)
}

cat("\n======================================================================\n")
cat("All cohorts complete. Results under:\n")
cat(sprintf("  %s\n", base_out_dir))
cat("======================================================================\n")
