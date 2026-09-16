#!/usr/bin/env Rscript
# =============================================================================
# 12_publication_panels_iptw.R
#
# Publication-ready figures for RCS non-linear interaction analysis
# using ROUTE B (composite cohort + IPTW-weighted Cox).
#
# Comparisons (two composite cohorts):
#   THEN_I  : HAIC_then_I   vs HAIC_alone  (trt_haic_then_i)
#   THEN_IT : HAIC_then_I+T vs HAIC_alone  (trt_haic_then_it)
#
# Biomarkers (5): AFP, PIVKA, SII, PLR, NLR
# Timepoints (3): Baseline, Pre-IT, Pre-IT Change Rate
#
# Outputs (in ./iptw/{landmark,total_os}/):
#   Fig_Main_RCS_5indicators.{pdf,png,tiff}              (wider, landscape)
#   Fig_Supp_RCS_Baseline.{pdf,png,tiff}
#   Fig_Supp_RCS_PreIT.{pdf,png,tiff}
#   Fig_Supp_RCS_PreIT_ChangeRate.{pdf,png,tiff}
#
# Primary endpoint: 42-day landmark OS (IT-appropriate).
# =============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(rms)
  library(ggplot2)
  library(dplyr)
  library(gridExtra)
  library(glmnet)
  library(grid)
})

# -- Paths --------------------------------------------------------------------
args_all <- commandArgs(trailingOnly = FALSE)
fa <- args_all[grepl("^--file=", args_all)]
SCRIPT_DIR <- if (length(fa)) {
  dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/"))
} else getwd()
.COMMON_DIR <- normalizePath(file.path(SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))  # workspace layout (see common/paths.R)

COMPOSITE_DIR <- RCS_COHORT_DIR
PROJECT_ROOT  <- WORKSPACE
OUT_ROOT <- file.path(PROJECT_ROOT, "output", "step1_rcs_interaction",
                      "afp_pivka_composite", "publication_figures")
OUT_LM   <- file.path(OUT_ROOT, "landmark")
OUT_TOT  <- file.path(OUT_ROOT, "total_os")
dir.create(OUT_LM,  showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_TOT, showWarnings = FALSE, recursive = TRUE)

# -- Analysis knobs -----------------------------------------------------------
RMS_RCS_NK <- suppressWarnings(as.integer(Sys.getenv("RMS_RCS_NK", "3")))
if (is.na(RMS_RCS_NK) || RMS_RCS_NK < 3L) RMS_RCS_NK <- 3L
# 默认 200，与主 RCS 分析（07_rcs_interaction_matched.R）和 Methods/§S11.7 的
# "200 resamples" 一致。此前默认 300 使图脚注与正文互相打架（审计 I4）。
N_BOOT <- suppressWarnings(as.integer(Sys.getenv("RMS_RCS_N_BOOT", "200")))
if (is.na(N_BOOT) || N_BOOT < 2L) N_BOOT <- 200L
MIN_N  <- 50L
LANDMARK_MONTHS <- 42 / 30.44

cat("SCRIPT_DIR:", SCRIPT_DIR,
    "\nCOMPOSITE_DIR:", COMPOSITE_DIR,
    "\nRMS_RCS_NK:", RMS_RCS_NK, "| N_BOOT:", N_BOOT, "\n\n")

# -- Cohorts of interest (Route B: composite + IPTW) --------------------------
COHORTS <- list(
  list(id = "THEN_I",  csv = "composite_THEN_I_cohort.csv",
       trt_col = "trt_haic_then_i",
       trt_label = "HAIC_deferred_I",   ctrl_label = "HAIC_alone"),
  list(id = "THEN_IT", csv = "composite_THEN_IT_cohort.csv",
       trt_col = "trt_haic_then_it",
       trt_label = "HAIC_deferred_I+T", ctrl_label = "HAIC_alone")
)

# -- 3 biomarkers, each at the timepoint actually used by the TTE decision rule --
#
# 业主 2026-08-01 裁决：主图只保留 TTE 决策规则实际使用的三个指标与时间点，
# 去掉 NLR 与 SII（二者已于 IT_RULES_v3 从规则中移除，见 COMPARISON.md §16.2）。
#   AFP    -> pre-IT 变化率（规则：afp_chg_pct   > -52.1% / -52.9%）
#   PIVKA  -> pre-IT 变化率（规则：pivka_chg_pct > -59.9% / -43.7%）
#   PLR    -> pre-IT 绝对值（规则：plr_t         >  96.9  /  115.8）
#
# 保持「单行 × 三列」结构，使下方 arrangeGrob 的 grob 索引算术（n_cols = 6
# = 3 指标 × 2 臂）原样成立；原 5x3 版备份为 12_publication_panels_iptw.R.bak5x3。
INDICATORS <- list(
  list(row = "Biomarker", cols = list(
    list(col = "afp_change_pre_it",   type = "dynamic", log = FALSE,
         lab = "AFP change (%)"),
    list(col = "pivka_change_pre_it", type = "dynamic", log = FALSE,
         lab = "PIVKA-II change (%)"),
    list(col = "plr_pre_it",          type = "static",  log = FALSE,
         lab = "PLR (pre-IT)")))
)

TIMEPOINT_HEADERS <- c("AFP  (pre-IT change rate)",
                       "PIVKA-II  (pre-IT change rate)")

# 第三列两行统一取 pre-IT 变化率（作者 2026-08-16 裁决，取代 2026-08-13 的按行分歧）：
#   两行都画 plr_change_pre_it —— 切点由 build/06_derive_trigger_cutpoints.py 的
#   plr_change_pre_it 导出（逐病人精确匹配到首次 ICI 前 30 天内最近一次检验），
#   不是粗代理 plr_change_pre3（固定第 3 次随访节点；两者是并存的不同变量，
#   不是同一变量的别名——本图前两列 afp/pivka 用的也是 _pre_it 族，与此一致）。
#
#   为什么改：原先 THEN_IT 行画静态 plr_pre_it，理由是该臂的决策规则保留了静态
#   pre-IT PLR 触发条件。但 IT_RULES_E2 下该臂的规则是「静态 PLR>64.76 **且**
#   PLR 降幅<38.51%」，变化率本就是规则的一半；且 plr_change_pre_it 在 THEN_IT
#   里本身显著（P[int]=.0020）。两行统一为变化率后，三列时间状态一致、两行可直接
#   对读，图底那段解释行间差异的注释也随之取消。
#   代价：本图不再展示该臂规则里静态触发那一半，静态 PLR 的曲线见按时间状态分组的
#   补充图 Fig_Supp_RCS_PreIT。
COL3_BY_ROW <- list(
  THEN_I  = list(col = "plr_change_pre_it", type = "dynamic", log = FALSE,
                 lab = "PLR change (%)",    header = "PLR (pre-IT change rate)"),
  THEN_IT = list(col = "plr_change_pre_it", type = "dynamic", log = FALSE,
                 lab = "PLR change (%)",    header = "PLR (pre-IT change rate)")
)

# -- Propensity score variables (ridge logistic) ------------------------------
PS_VARS_STATIC <- c("albi_bl", "inr", "plt",
                    "tumor_max_diameter_cm", "tumor_count_enc",
                    "pvtt_grade", "hvtt_binary", "ivc_ra_binary", "ascites_score_enc",
                    "log_afp_bl", "log_pivka_bl",
                    "metastasis_binary", "lymph_node_binary",
                    "neut_bl", "lymph_bl", "mono_bl")
PS_VARS_DYN_EXTRA <- c("afp_pre_it", "pivka_pre_it",
                       "albi_pre_it", "neut_pre_it", "ast_pre_it", "alt_pre_it",
                       "afp_change_pre_it", "pivka_change_pre_it")

# -- IPTW: ridge logistic PS, stabilized weights, clipped to [0.05, 0.95] -----
compute_iptw <- function(df_in, trt_col, ps_vars_base) {
  ps_use <- ps_vars_base[ps_vars_base %in% names(df_in)]
  ps_use <- ps_use[sapply(ps_use,
                          function(v) sd(df_in[[v]], na.rm = TRUE) > 0)]
  df_cc <- df_in[complete.cases(df_in[, ps_use, drop = FALSE]), ]
  if (nrow(df_cc) < 20) return(df_cc[0, , drop = FALSE])
  X_sc <- scale(as.matrix(df_cc[, ps_use, drop = FALSE]))
  y    <- df_cc[[trt_col]]
  cv_fit  <- cv.glmnet(X_sc, y, family = "binomial", alpha = 0, nfolds = 5)
  ps_prob <- as.numeric(predict(cv_fit, newx = X_sc,
                                s = "lambda.min", type = "response"))
  ps_prob <- pmin(pmax(ps_prob, 0.05), 0.95)
  p_treat <- mean(y)
  df_cc$sw <- ifelse(df_cc[[trt_col]] == 1,
                     p_treat / ps_prob, (1 - p_treat) / (1 - ps_prob))
  df_cc
}

# -- Helpers: anova p, curve prediction ---------------------------------------
parse_anova_p <- function(cell) {
  x <- as.character(cell)[1]
  if (is.na(x) || !nzchar(x)) return(NA_real_)
  if (grepl("^<", x)) return(suppressWarnings(as.numeric(sub("^<\\.?", "", x))))
  suppressWarnings(as.numeric(x))
}

extract_rms_anova_p <- function(fit, trt_col) {
  a  <- anova(fit); rn <- rownames(a)
  pcol <- if ("P" %in% colnames(a)) "P" else ncol(a)
  int_p    <- NA_real_; nonlin_p <- NA_real_
  idx_int <- grep(paste0("^", trt_col, " \\* [^\\(]+  \\(Factor\\+Higher Order Factors\\)$"), rn)
  if (length(idx_int)) int_p <- parse_anova_p(a[idx_int[1], pcol])
  idx_nl <- grep("Nonlinear Interaction : f(A,B) vs. AB", rn, fixed = TRUE)
  if (length(idx_nl)) nonlin_p <- parse_anova_p(a[idx_nl[1], pcol])
  list(int_p = int_p, nonlin_p = nonlin_p)
}

# -- Canonical interaction P: 读流水线自己的 anova summary ---------------------
#
# 本脚本原先在每个面板里自己做一次 IPTW 重拟合，并把该拟合的 anova P 印在图上。
# 那套 P 与正文段 66–68 引用的 step1 anova summary 不是同一次计算，六个面板里
# 有三个对不上（审计 I3）。正文引的是流水线**声明的**交互检验，故以 anova
# summary 为准；曲线与置信带仍来自本脚本的拟合（只是示意），P 值改为读源。
ANOVA_ROOT <- file.path(PROJECT_ROOT, "output", "step1_rcs_interaction",
                        "afp_pivka_composite")
.anova_cache <- new.env(parent = emptyenv())

anova_summary_p <- function(trt_col, surv_time_col, var_col, plot_type) {
  cid <- switch(trt_col,
                trt_haic_then_i  = "THEN_I",
                trt_haic_then_it = "THEN_IT", NA_character_)
  tsd <- if (identical(surv_time_col, "os_lm")) "landmark" else "total_os"
  grp <- if (identical(plot_type, "dynamic")) "dynamic" else "static"
  if (is.na(cid)) return(NULL)
  key <- paste(cid, tsd, grp, sep = "|")
  if (!exists(key, envir = .anova_cache)) {
    f <- file.path(ANOVA_ROOT, cid, tsd,
                   sprintf("all_%s_anova_summary.csv", grp))
    assign(key, if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE)
                else NULL, envir = .anova_cache)
  }
  d <- get(key, envir = .anova_cache)
  if (is.null(d) || !"variable" %in% names(d)) return(NULL)
  r <- d[d$variable == var_col, , drop = FALSE]
  if (nrow(r) != 1L) return(NULL)
  list(int_p = as.numeric(r$interaction_p[1]),
       nonlin_p = as.numeric(r$nonlinear_interaction_p[1]),
       n = as.integer(r$n[1]))
}

fit_boot_cph_iptw <- function(df_b, surv_time_col, nk, trt_col) {
  dd_b <- suppressWarnings(datadist(df_b[, c(trt_col, "rcsx"), drop = FALSE]))
  options(datadist = dd_b)
  fml <- as.formula(paste0(
    "Surv(", surv_time_col, ", death_status) ~ ", trt_col,
    " * rcs(rcsx, ", nk, ")"))
  cph(fml, data = df_b, weights = sw, x = TRUE, y = TRUE, robust = FALSE)
}

predict_hr_curve <- function(fit, x_grid, trt_col) {
  nd1 <- setNames(data.frame(1L, x_grid), c(trt_col, "rcsx"))
  nd0 <- setNames(data.frame(0L, x_grid), c(trt_col, "rcsx"))
  exp(as.numeric(predict(fit, nd1, type = "lp")) -
      as.numeric(predict(fit, nd0, type = "lp")))
}

# 交叉点记账：本图的 HR 参考线交叉点此前只画在面板上、不落盘，导致 TTE 规则
# 只能从 route A（PSM 未加权）导出，与本图（route B）标注的数不一致。
# 作者 2026-08-31 裁决：规则改用本图自身的交叉点，故此处把每个面板算出的
# cross_list 累积下来，脚本末尾写成 CSV，供 build/06_derive_trigger_cutpoints.py 消费。
CROSS_LOG <- list()

find_crossings <- function(df_plot, hr_ref) {
  cps <- numeric(0)
  for (i in seq_len(nrow(df_plot) - 1)) {
    y1 <- df_plot$hr[i] - hr_ref; y2 <- df_plot$hr[i + 1] - hr_ref
    if (y1 * y2 < 0) {
      frac <- (hr_ref - df_plot$hr[i]) / (df_plot$hr[i + 1] - df_plot$hr[i])
      cps  <- c(cps, df_plot$x[i] + frac * (df_plot$x[i + 1] - df_plot$x[i]))
    }
  }
  cps
}

# -- Derive missing columns ---------------------------------------------------
derive_cols <- function(df) {
  if (!"sii_bl" %in% names(df) && all(c("plt", "nlr_bl") %in% names(df)))
    df$sii_bl <- df$plt * df$nlr_bl
  if (!"nlr_pre_it" %in% names(df) && all(c("neut_pre_it", "lymph_pre_it") %in% names(df)))
    df$nlr_pre_it <- df$neut_pre_it / ifelse(df$lymph_pre_it == 0, NA, df$lymph_pre_it)
  if (!"plr_pre_it" %in% names(df) && all(c("plt_pre_it", "lymph_pre_it") %in% names(df)))
    df$plr_pre_it <- df$plt_pre_it / ifelse(df$lymph_pre_it == 0, NA, df$lymph_pre_it)
  if (!"sii_pre_it" %in% names(df) && all(c("plt_pre_it", "neut_pre_it", "lymph_pre_it") %in% names(df)))
    df$sii_pre_it <- df$plt_pre_it * df$neut_pre_it / ifelse(df$lymph_pre_it == 0, NA, df$lymph_pre_it)
  if (!"albi_pre_it" %in% names(df) && all(c("tbil_pre_it", "alb_pre_it") %in% names(df)))
    df$albi_pre_it <- ifelse(df$tbil_pre_it > 0 & !is.na(df$tbil_pre_it) & !is.na(df$alb_pre_it),
                             0.66 * log10(df$tbil_pre_it) - 0.085 * df$alb_pre_it, NA)

  change_map <- list(
    list(pre = "afp_pre_it",   bl = "afp",     out = "afp_change_pre_it"),
    list(pre = "pivka_pre_it", bl = "pivka",   out = "pivka_change_pre_it"),
    list(pre = "sii_pre_it",   bl = "sii_bl",  out = "sii_change_pre_it"),
    list(pre = "plr_pre_it",   bl = "plr_bl",  out = "plr_change_pre_it"),
    list(pre = "nlr_pre_it",   bl = "nlr_bl",  out = "nlr_change_pre_it"))
  for (m in change_map) {
    if (!(m$out %in% names(df)) && all(c(m$pre, m$bl) %in% names(df))) {
      bl_v <- as.numeric(df[[m$bl]]); pv <- as.numeric(df[[m$pre]])
      df[[m$out]] <- ifelse(!is.na(bl_v) & !is.na(pv) & bl_v != 0,
                            (pv - bl_v) / abs(bl_v) * 100, NA)
    }
  }
  if (!"os_lm" %in% names(df))
    df$os_lm <- df$os_months - LANDMARK_MONTHS
  df
}

# -- Single panel (IPTW, publication styling) ---------------------------------
make_panel <- function(df, var_col, var_x_label, surv_time_col, plot_type,
                       log_transform = FALSE, trt_col,
                       ps_vars_base, show_y_axis = TRUE, show_x_title = TRUE,
                       favours_trt = NULL) {
  set.seed(42)   # compute_iptw 用 cv.glmnet 的 5 折 CV，不定种子则每次跑出的
                 # 权重（进而曲线）都不同；定种子后本图可重现。
  df_w <- compute_iptw(df, trt_col, ps_vars_base)
  df_w <- df_w[!is.na(df_w[[var_col]]), ]
  n <- nrow(df_w)
  if (n < MIN_N) {
    return(ggplot() +
      annotate("text", x = 0.5, y = 0.5,
               label = paste0("Insufficient data\n(n=", n, ")"),
               size = 3, color = "grey50") + theme_void())
  }

  if (plot_type == "static" && log_transform) {
    df_w$rcsx <- log1p(pmax(df_w[[var_col]], 0))
  } else {
    df_w$rcsx <- df_w[[var_col]]
  }
  x_vals <- df_w$rcsx
  nk <- RMS_RCS_NK
  dd <- suppressWarnings(datadist(df_w[, c(trt_col, "rcsx"), drop = FALSE]))
  options(datadist = dd)

  out <- tryCatch({
    fml <- as.formula(paste0("Surv(", surv_time_col,
                             ", death_status) ~ ", trt_col,
                             " * rcs(rcsx, ", nk, ")"))
    fit <- cph(fml, data = df_w, weights = sw,
               x = TRUE, y = TRUE, robust = FALSE)
    ap  <- extract_rms_anova_p(fit, trt_col)

    xlim   <- quantile(df_w$rcsx, c(0.05, 0.95))
    x_grid <- seq(xlim[1], xlim[2], length.out = 200)
    hr_c   <- predict_hr_curve(fit, x_grid, trt_col)

    set.seed(42)
    boot <- matrix(NA_real_, N_BOOT, length(x_grid))
    for (b in seq_len(N_BOOT)) {
      idx  <- sample.int(nrow(df_w), replace = TRUE)
      tryCatch({
        fit_b <- fit_boot_cph_iptw(df_w[idx, ], surv_time_col, nk, trt_col)
        boot[b, ] <- predict_hr_curve(fit_b, x_grid, trt_col)
      }, error = function(e) NULL)
    }
    hr_lo <- apply(boot, 2, quantile, 0.025, na.rm = TRUE)
    hr_hi <- apply(boot, 2, quantile, 0.975, na.rm = TRUE)
    eps <- 0.05
    hr_lo[is.na(hr_lo)] <- eps
    hr_hi[is.na(hr_hi)] <- pmax(10, hr_c, na.rm = TRUE)
    hr_lo <- pmax(hr_lo, eps); hr_hi <- pmax(hr_hi, hr_lo * 1.001)
    hr_c  <- pmax(hr_c,  eps)

    HR_REFS    <- c(1.0, 0.85, 0.7)
    REF_COLORS <- c("#333333", "#0072B2", "#DC0000")
    REF_LT     <- c("dashed", "dotdash", "dotdash")
    REF_LW     <- c(0.7, 0.55, 0.55)

    plot_df    <- data.frame(x = x_grid, hr = hr_c, hr_lo = hr_lo, hr_hi = hr_hi)
    cross_list <- lapply(HR_REFS, function(r) find_crossings(plot_df, r))

    # 落盘用记账（见文件顶部 CROSS_LOG 说明）。static+log 面板的 x 在 log1p 尺度上，
    # 与面板标注一样反变换回原始刻度；dynamic/线性面板原样记。
    cross_raw <- lapply(cross_list, function(cps) {
      if (plot_type == "static" && log_transform) expm1(cps) else cps
    })
    CROSS_LOG[[length(CROSS_LOG) + 1L]] <<- data.frame(
      trt_col   = trt_col,
      variable  = var_col,
      plot_type = plot_type,
      timescale = if (surv_time_col == "os_lm") "landmark" else "total_os",
      n         = n,
      n_cross_hr10  = length(cross_raw[[1]]),
      cross1_hr10   = if (length(cross_raw[[1]])) cross_raw[[1]][1] else NA_real_,
      cross2_hr10   = if (length(cross_raw[[1]]) > 1) cross_raw[[1]][2] else NA_real_,
      n_cross_hr085 = length(cross_raw[[2]]),
      cross1_hr085  = if (length(cross_raw[[2]])) cross_raw[[2]][1] else NA_real_,
      n_cross_hr07  = length(cross_raw[[3]]),
      cross1_hr07   = if (length(cross_raw[[3]])) cross_raw[[3]][1] else NA_real_,
      stringsAsFactors = FALSE)

    ok_rug <- is.finite(x_vals) & x_vals >= xlim[1] & x_vals <= xlim[2]
    rug_x  <- x_vals[ok_rug]

    p <- ggplot(plot_df, aes(x = x)) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.25, ymax = 1,
               fill = "#E8F5E9", alpha = 0.30) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1, ymax = 2.5,
               fill = "#FFF3E0", alpha = 0.30) +
      geom_ribbon(aes(ymin = hr_lo, ymax = hr_hi),
                  fill = "#3C5488", alpha = 0.20) +
      geom_line(aes(y = hr), color = "#3C5488", linewidth = 1.3)

    for (ri in seq_along(HR_REFS)) {
      p <- p + geom_hline(yintercept = HR_REFS[ri], linetype = REF_LT[ri],
                          color = REF_COLORS[ri], linewidth = REF_LW[ri],
                          alpha = 0.9)
    }

    cross_y_labels <- c(1.45, 0.57, 0.41)
    for (ri in seq_along(HR_REFS)) {
      cps <- cross_list[[ri]]
      if (length(cps) > 0) {
        for (cp in cps) {
          if (plot_type == "static" && log_transform) {
            lab <- sprintf("%.3g", expm1(cp))
          } else if (plot_type == "dynamic") {
            # 一位小数：与正文/Methods 印的切点逐位一致（作者 2026-09-13），取整会显得对不上。
            lab <- sprintf("%.1f%%", cp)
          } else {
            lab <- sprintf("%.3g", cp)
          }
          p <- p +
            geom_vline(xintercept = cp, linetype = "dotted",
                       color = REF_COLORS[ri], linewidth = 0.65, alpha = 0.85) +
            annotate("point", x = cp, y = HR_REFS[ri],
                     color = REF_COLORS[ri], size = 1.4, shape = 18) +
            annotate("label", x = cp, y = cross_y_labels[ri], label = lab,
                     color = REF_COLORS[ri], size = 2.5, fontface = "bold",
                     fill = "white", label.size = 0.15,
                     label.padding = unit(0.10, "lines"))
        }
      }
    }

    if (plot_type == "dynamic") {
      p <- p + geom_vline(xintercept = 0, linetype = "dotted",
                          color = "#888888", linewidth = 0.65)
    }

    # P[int] / P[nl] / n 一并取自流水线的 anova summary（正文段 66–68 引的同一套）；
    # 取不到时退回本面板拟合，并在日志里报出来，绝不静默。
    src <- anova_summary_p(trt_col, surv_time_col, var_col, plot_type)
    if (is.null(src) || is.na(src$int_p)) {
      cat("      [WARN] no anova summary for", var_col,
          "- falling back to panel refit\n")
      src <- list(int_p = ap$int_p, nonlin_p = ap$nonlin_p, n = n)
    }
    p_sub <- sprintf("P[int]=%s | P[nl]=%s | n=%d",
       ifelse(is.na(src$int_p),    "NA", sprintf("%.3f", src$int_p)),
       ifelse(is.na(src$nonlin_p), "NA", sprintf("%.3f", src$nonlin_p)),
       src$n)

    p <- p +
      geom_rug(data = data.frame(xr = rug_x), aes(x = xr),
               sides = "b", alpha = 0.3, color = "#333333",
               length = unit(1.8, "mm"), linewidth = 0.3,
               inherit.aes = FALSE) +
      labs(title = NULL, subtitle = p_sub,
           x = if (show_x_title) var_x_label else NULL,
           y = if (show_y_axis) "Hazard ratio (95% CI)" else NULL) +
      scale_y_log10(breaks = c(0.3, 0.5, 0.7, 1.0, 1.5, 2.0),
                    labels = c("0.3", "0.5", "0.7", "1.0", "1.5", "2.0")) +
      coord_cartesian(ylim = c(0.25, 2.5), xlim = xlim) +
      theme_bw(base_size = 9, base_family = "sans") +
      theme(
        plot.subtitle = element_text(size = 7, hjust = 0.5, color = "grey30",
                                     margin = margin(t = 1, b = 2)),
        axis.text     = element_text(size = 7, color = "black"),
        axis.title.x  = element_text(size = 8, margin = margin(t = 2)),
        axis.title.y  = element_text(size = 8, margin = margin(r = 2)),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
        panel.border  = element_rect(color = "black", linewidth = 0.6),
        plot.margin   = margin(3, 4, 2, 3)
      )

    if (!show_y_axis) {
      p <- p + theme(axis.text.y = element_blank(),
                     axis.ticks.y = element_blank(),
                     axis.title.y = element_blank())
    }

    # HR = 1 两侧的方向标注（只画在每行最左侧面板，避免重复）。
    # 注意方向：这里 HR = h(加药) / h(HAIC alone)，所以
    #   HR < 1（1.0 线以下）= 加药更优；HR > 1（线以上）= 单纯 HAIC 更优。
    if (show_y_axis && !is.null(favours_trt)) {
      x_anno <- xlim[1] + 0.02 * (xlim[2] - xlim[1])
      p <- p +
        annotate("text", x = x_anno, y = 2.15, hjust = 0, size = 2.5,
                 color = "grey25", fontface = "italic",
                 label = "\u2191 favours HAIC alone") +
        annotate("text", x = x_anno, y = 0.285, hjust = 0, size = 2.5,
                 color = "grey25", fontface = "italic",
                 label = paste0("\u2193 favours ", favours_trt))
    }

    if (plot_type == "static" && log_transform) {
      raw_range <- expm1(xlim)
      cand <- c(1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000,
                10000, 20000, 50000, 100000, 200000, 500000)
      rt <- cand[cand >= raw_range[1] & cand <= raw_range[2]]
      if (length(rt) < 3) { rt <- pretty(raw_range, n = 4); rt <- rt[rt > 0] }
      if (length(rt) > 5) rt <- rt[seq(1, length(rt), length.out = 5)]
      fmt <- function(v) ifelse(v >= 1000, sprintf("%gK", v/1000),
                         ifelse(v >= 1, sprintf("%g", v), sprintf("%.1f", v)))
      p <- p + scale_x_continuous(breaks = log1p(rt), labels = fmt(rt),
                                   limits = xlim,
                                   expand = expansion(mult = c(0.02, 0.02)))
    } else {
      p <- p + scale_x_continuous(limits = xlim,
                                   expand = expansion(mult = c(0.03, 0.03)))
    }
    p
  }, error = function(e) {
    cat("    ERROR [", var_col, "]:", conditionMessage(e), "\n")
    ggplot() + annotate("text", x = 0.5, y = 0.5, label = "Model failed",
                        size = 3, color = "red") + theme_void()
  })
  out
}

# -- Text grobs ---------------------------------------------------------------
txt_grob <- function(label, size = 10, face = "plain", col = "black",
                     rot = 0, fill = NA) {
  g <- textGrob(label, rot = rot,
                gp = gpar(fontsize = size, fontface = face, col = col,
                          fontfamily = "sans"))
  if (!is.na(fill)) {
    g <- grobTree(rectGrob(gp = gpar(fill = fill, col = NA)), g)
  }
  g
}

panel_label_grob <- function(label) {
  grobTree(
    rectGrob(gp = gpar(fill = "white", col = NA)),
    textGrob(label, x = 0.02, y = 0.5, just = c("left", "center"),
             gp = gpar(fontsize = 13, fontface = "bold", col = "black",
                       fontfamily = "sans"))
  )
}

# -- Build a 5 x 3 block for one cohort ---------------------------------------
build_block <- function(df, surv_time_col, trt_col, show_x_titles = TRUE,
                        favours_lab = NULL, cohort_id = NULL) {
  plots <- vector("list", length(INDICATORS) * 3)
  for (ri in seq_along(INDICATORS)) {
    ind <- INDICATORS[[ri]]
    for (ci in seq_along(ind$cols)) {
      cfg <- ind$cols[[ci]]
      # 第三列（最后一列）按 cohort 分派（COL3_BY_ROW）——见文件顶部说明。
      if (ci == length(ind$cols) && !is.null(cohort_id) &&
          !is.null(COL3_BY_ROW[[cohort_id]])) {
        c3  <- COL3_BY_ROW[[cohort_id]]
        cfg <- list(col = c3$col, type = c3$type, log = c3$log, lab = c3$lab)
      }
      idx <- (ri - 1) * 3 + ci
      ps_base <- if (cfg$type == "dynamic")
                   c(PS_VARS_STATIC, PS_VARS_DYN_EXTRA)
                 else PS_VARS_STATIC
      xlab <- if (!is.null(cfg$lab)) cfg$lab else
              if (cfg$type == "dynamic") "Change (%)" else
              if (cfg$log) paste0(ind$row, " (log-scale)") else ind$row
      cat(sprintf("    [%s] %s\n", ind$row, cfg$col))
      if (cfg$col %in% names(df)) {
        plots[[idx]] <- make_panel(
          df, var_col = cfg$col, var_x_label = xlab,
          surv_time_col = surv_time_col, plot_type = cfg$type,
          log_transform = cfg$log, trt_col = trt_col,
          ps_vars_base = ps_base,
          show_y_axis = (ci == 1), show_x_title = show_x_titles,
          favours_trt = favours_lab)
      } else {
        plots[[idx]] <- ggplot() +
          annotate("text", x = 0.5, y = 0.5, label = "N/A",
                   size = 3, color = "grey60") + theme_void()
      }
    }
  }
  plots
}

# -- Main figure: 5 x 6 (two cohorts side-by-side), landscape -----------------
build_main_figure <- function(data_list, surv_time_col) {
  blocks <- lapply(seq_along(COHORTS), function(i)
    build_block(data_list[[i]], surv_time_col, COHORTS[[i]]$trt_col,
                show_x_titles = TRUE,
                favours_lab = gsub("_", " ", COHORTS[[i]]$trt_label),
                cohort_id = COHORTS[[i]]$id))

  # 两行布局（业主 2026-08-01 裁决）：每行一个队列，行内三列为三个指标。
  # 原版是两队列左右并排、索引硬编码为 5 指标情形（31L/33L-38L），在 1 行时已越界；
  # 此处全部改为由 grob 数量推导，与指标数解耦。
  plots <- list()
  for (pi in seq_along(COHORTS)) {
    for (ci in seq_along(INDICATORS[[1]]$cols)) {
      plots <- c(plots, list(blocks[[pi]][[ci]]))
    }
  }
  plot_grobs <- lapply(plots, ggplotGrob)

  n_ind <- length(INDICATORS[[1]]$cols)
  n_coh <- length(COHORTS)

  cohort_headers <- lapply(COHORTS, function(c)
    txt_grob(sprintf("%s  vs  %s",
                     gsub("_", " ", c$trt_label),
                     gsub("_", " ", c$ctrl_label)),
             size = 14, face = "bold", col = "white", fill = "#2E4E7E"))

  # 指标表头：第三列（PLR）按 cohort 分派两行文本（第一行统一 "PLR"，第二行按
  # COL3_BY_ROW[[id]]$header 的括号内容分行），故表头不再全图共用一行，改为
  # 逐队列各一份。
  sub_headers <- unlist(lapply(COHORTS, function(c) {
    c3 <- COL3_BY_ROW[[c$id]]
    col3_hdr <- if (!is.null(c3)) sub("^PLR ", "PLR\n", c3$header) else "PLR  (pre-IT)"
    hdrs <- c(TIMEPOINT_HEADERS, col3_hdr)
    lapply(hdrs, function(h) txt_grob(h, size = 13, face = "bold", col = "#1A1A1A"))
  }), recursive = FALSE)

  panel_labels <- lapply(LETTERS[seq_len(n_coh)], panel_label_grob)

  all_grobs <- c(plot_grobs, cohort_headers, sub_headers, panel_labels)
  i_coh  <- length(plot_grobs)                      # 队列标题起点
  i_sub  <- i_coh + n_coh                           # 指标表头起点（每队列 n_ind 个）
  i_lab  <- i_sub + n_coh * n_ind                   # 面板字母起点

  # 行序：[队列标题 / 该队列指标表头 / 该队列三格] × n_coh
  lm <- matrix(NA_integer_, nrow = 3 * n_coh, ncol = 1 + n_ind)
  for (pi in seq_len(n_coh)) {
    r_title <- 1L + (pi - 1L) * 3L
    r_hdr   <- r_title + 1L
    r_pnl   <- r_title + 2L
    lm[r_title, 2:(1 + n_ind)] <- i_coh + pi
    lm[r_hdr, 2:(1 + n_ind)] <- (i_sub + (pi - 1L) * n_ind + 1L):(i_sub + pi * n_ind)
    lm[r_pnl, 1] <- i_lab + pi
    s0 <- (pi - 1L) * n_ind
    lm[r_pnl, 2:(1 + n_ind)] <- (s0 + 1L):(s0 + n_ind)
  }

  widths  <- unit.c(unit(0.75, "cm"), unit(rep(1, n_ind), "null"))
  heights <- unit.c(rep(unit.c(unit(0.85, "cm"), unit(1.1, "cm"), unit(1, "null")), n_coh))

  # 图底原有五行注释已取消（作者 2026-08-16 裁决）：其中的方法学细节
  # （IPTW-Cox、ridge PS、权重截断 [0.05, 0.95]、RCS 3 knots、bootstrap 200 次、
  # P[int]/P[nl] 为似然比交互检验）在补充材料 Methods 里已全部写明，图上重复一遍
  # 只是占版面；末三行解释「第三列按行取不同时间状态」，两行统一为变化率后已不成立。
  arrangeGrob(
    grobs = all_grobs, layout_matrix = lm,
    widths = widths, heights = heights)
}

# -- Supplementary figure: 5 x 2 (one timepoint x two cohorts) ---------------
build_supp_figure <- function(data_list, surv_time_col, tp_index, tp_title) {
  plots <- vector("list", length(INDICATORS) * 2)
  for (ri in seq_along(INDICATORS)) {
    ind <- INDICATORS[[ri]]
    cfg <- ind$cols[[tp_index]]
    ps_base <- if (cfg$type == "dynamic")
                 c(PS_VARS_STATIC, PS_VARS_DYN_EXTRA)
               else PS_VARS_STATIC
    xlab <- if (cfg$type == "dynamic") "Change (%)" else
            if (cfg$log) paste0(ind$row, " (log-scale)") else ind$row
    for (pi in seq_along(COHORTS)) {
      idx <- (ri - 1) * 2 + pi
      df  <- data_list[[pi]]
      trt_col <- COHORTS[[pi]]$trt_col
      cat(sprintf("    [%s | %s] %s\n", ind$row, COHORTS[[pi]]$id, cfg$col))
      if (cfg$col %in% names(df)) {
        plots[[idx]] <- make_panel(
          df, var_col = cfg$col, var_x_label = xlab,
          surv_time_col = surv_time_col, plot_type = cfg$type,
          log_transform = cfg$log, trt_col = trt_col,
          ps_vars_base = ps_base,
          show_y_axis = (pi == 1), show_x_title = TRUE)
      } else {
        plots[[idx]] <- ggplot() +
          annotate("text", x = 0.5, y = 0.5, label = "N/A") + theme_void()
      }
    }
  }
  plot_grobs <- lapply(plots, ggplotGrob)

  cohort_headers <- lapply(COHORTS, function(c)
    txt_grob(sprintf("%s  vs  %s",
                     gsub("_", " ", c$trt_label),
                     gsub("_", " ", c$ctrl_label)),
             size = 11, face = "bold", col = "white", fill = "#2E4E7E"))
  row_labels <- lapply(INDICATORS, function(ind)
    txt_grob(ind$row, size = 12, face = "bold", rot = 90))

  all_grobs <- c(plot_grobs, cohort_headers, row_labels)
  n_rows <- length(INDICATORS); n_cols <- 2
  lm <- matrix(NA_integer_, nrow = 1 + n_rows, ncol = 1 + n_cols)
  lm[1, 2] <- length(plot_grobs) + 1L
  lm[1, 3] <- length(plot_grobs) + 2L
  for (ri in seq_len(n_rows)) {
    lm[ri + 1, 1] <- length(plot_grobs) + 2L + ri
    s <- (ri - 1) * n_cols + 1L
    lm[ri + 1, 2:3] <- s:(s + 1L)
  }
  widths  <- unit.c(unit(0.55, "cm"), unit(rep(1, n_cols), "null"))
  heights <- unit.c(unit(0.70, "cm"), unit(rep(1, n_rows), "null"))

  arrangeGrob(
    grobs = all_grobs, layout_matrix = lm,
    widths = widths, heights = heights,
    top = textGrob(tp_title, gp = gpar(fontsize = 13, fontface = "bold",
                                       fontfamily = "sans")),
    bottom = textGrob(
      sprintf(paste0("Hazard ratio from IPTW-weighted Cox model with ",
                     "restricted cubic splines (knots=%d); bootstrap 95%% CI ",
                     "(B=%d)."), RMS_RCS_NK, N_BOOT),
      gp = gpar(fontsize = 8, col = "grey30", fontfamily = "sans")))
}

# -- Save helper --------------------------------------------------------------
save_fig <- function(grob, out_dir, base_name, width, height) {
  ggsave(file.path(out_dir, paste0(base_name, ".pdf")),
         grob, width = width, height = height, device = "pdf",
         useDingbats = FALSE)
  ggsave(file.path(out_dir, paste0(base_name, ".png")),
         grob, width = width, height = height, dpi = 600, device = "png")
  tryCatch({
    ggsave(file.path(out_dir, paste0(base_name, ".tiff")),
           grob, width = width, height = height, dpi = 600,
           device = "tiff", compression = "lzw")
  }, error = function(e) cat("  (TIFF skipped:", conditionMessage(e), ")\n"))
  cat("  saved:", base_name, ".pdf/.png/.tiff\n")
}

# ===========================================================================
# MAIN
# ===========================================================================
data_list <- lapply(COHORTS, function(c) {
  csv_path <- file.path(COMPOSITE_DIR, c$csv)
  cat("\nLoading:", c$csv, "\n")
  if (!file.exists(csv_path))
    stop("Missing: ", csv_path,
         "\nRun 04_prepare_composite_datasets.py first")
  df <- read.csv(csv_path, stringsAsFactors = FALSE)
  df <- derive_cols(df)
  cat("  Rows:", nrow(df),
      "| ", c$trt_col, " counts:",
      paste(table(df[[c$trt_col]]), collapse = "/"), "\n")
  df
})

for (ts in list(
  list(col = "os_lm",     out = OUT_LM,  label = "Landmark OS (42 days)"),
  list(col = "os_months", out = OUT_TOT, label = "Total OS")
)) {
  cat("\n", strrep("=", 72), "\n", sep = "")
  cat("Timescale:", ts$label, "\n")
  cat(strrep("=", 72), "\n")

  data_list_f <- lapply(data_list, function(d) {
    if (ts$col == "os_lm") d[!is.na(d$os_lm) & d$os_lm > 0, ]
    else                   d[!is.na(d$os_months) & d$os_months > 0, ]
  })

  # ------ Main (wider, landscape) ------
  cat("\n[Main figure: 3 indicators x 2 cohorts, TTE-rule timepoints]\n")
  main_fig <- build_main_figure(data_list_f, ts$col)
  # 高度随行数由 5 行降为 1 行而收窄：沿用 10.0 会把单行面板拉得过高。
  # 3 列 × 2 行，面板接近 1:1：列宽 (14-0.3)/3 ≈ 4.57 英寸，两行面板 ≈ 9.1，
  # 加三条表头带 ≈ 1.0 -> 高 10.2。
  # 缩小画布使字号与线宽在成图上相对更大（业主 2026-08-01）。
  save_fig(main_fig, ts$out, "Fig_Main_RCS_5indicators",
           width = 10.0, height = 7.4)

  # ------ Supplementary (3 figures) ------
  for (ss in list(
    list(idx = 1, name = "Fig_Supp_RCS_Baseline",
         title = "Baseline biomarker x treatment interaction (RCS, IPTW)"),
    list(idx = 2, name = "Fig_Supp_RCS_PreIT",
         title = "Pre-IT biomarker x treatment interaction (RCS, IPTW)"),
    list(idx = 3, name = "Fig_Supp_RCS_PreIT_ChangeRate",
         title = "Pre-IT change rate x treatment interaction (RCS, IPTW)")
  )) {
    cat("\n[Supp figure:", ss$title, "]\n")
    sfig <- build_supp_figure(data_list_f, ts$col, ss$idx, ss$title)
    save_fig(sfig, ts$out, ss$name, width = 8.2, height = 13.5)
  }
}


# -- 交叉点落盘（TTE 规则的切点来源）-----------------------------------------
if (length(CROSS_LOG)) {
  cross_df <- do.call(rbind, CROSS_LOG)
  # 主图与补充图会重复拟合同一面板；make_panel 每次入口都 set.seed(42)，
  # 故重复行逐字相同，去重安全。
  cross_df <- unique(cross_df)
  cross_df <- cross_df[order(cross_df$timescale, cross_df$trt_col,
                             cross_df$plot_type, cross_df$variable), ]
  cp_path <- file.path(OUT_ROOT, "rcs_iptw_crosspoints.csv")
  write.csv(cross_df, cp_path, row.names = FALSE)
  cat("\nCrosspoints written:", cp_path, "|", nrow(cross_df), "rows\n")
} else {
  cat("\nWARNING: no crosspoints recorded\n")
}

cat("\n=== DONE. IPTW outputs at:", OUT_ROOT, "===\n")
