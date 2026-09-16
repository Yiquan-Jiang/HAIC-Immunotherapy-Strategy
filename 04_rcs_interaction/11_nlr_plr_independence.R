#!/usr/bin/env Rscript
# =============================================================================
# 11_nlr_plr_independence.R  —  NLR 与 PLR 交互作用「独立性」补充分析
#
# 研究问题:
#   NLR×免疫 与 PLR×免疫 这两个交互作用是否互相独立?
#   (即相互调整后, 各自是否仍带有增量的交互信息)
#   → 为「从 NLR / PLR 中选取一个作为决策规则」提供统计依据。
#
# 设计 (与用户确认):
#   队列   : Route B 复合队列, 4 个含免疫 arm 并列, 均 vs HAIC_alone
#            THEN_I / THEN_IT / I_CONC / IT_CONC
#   时间点 : baseline (nlr_bl/plr_bl) + pre-IT (nlr_pre_it/plr_pre_it)
#   时间尺度: total_os (os_months) + landmark (os_lm, 42 天)
#   终点   : OS
#   主分析 : IPTW 加权 Cox  ; 敏感性: 未加权 Cox
#   模型   : 线性(按 SD 标准化)为主 ; RCS(nk=3) 联合模型作敏感性
#
# 三条证据线:
#   (1) 共线性诊断   : Spearman/Pearson r, 交互项相关, VIF  → 能否分离
#   (2) 相互调整模型 : 单独 vs 联合的交互 HR 衰减;
#                      LRT(未加权, 有效似然) + robust Wald(加权) → 增量交互检验
#   (3) 判别比较     : AIC / BIC / C-index → 选哪个的依据
#
# 复用 09_rcs_interaction_composite_iptw.R 的 IPTW 与队列登记逻辑; 不修改任何原脚本。
# =============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(rms)
  library(glmnet)
})

set.seed(20260531)  # IPTW 的 cv.glmnet 交叉验证可复现

# ── 路径 ─────────────────────────────────────────────────────────────────────
SCRIPT_DIR <- Sys.getenv("AFP_PIVKA_SCRIPT_DIR", unset = "")
if (!nzchar(SCRIPT_DIR)) {
  tryCatch({
    args_all <- commandArgs(trailingOnly = FALSE)
    fa <- args_all[grepl("^--file=", args_all)]
    SCRIPT_DIR <- if (length(fa)) {
      dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/"))
    } else getwd()
  }, error = function(e) SCRIPT_DIR <<- getwd())
}
.COMMON_DIR <- normalizePath(file.path(SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))  # workspace layout (see common/paths.R)
PROJECT_ROOT <- WORKSPACE
OUT_ROOT <- file.path(PROJECT_ROOT, "output", "step1_rcs_interaction", "afp_pivka_composite")

# ── 4 个含免疫 arm (与 01 脚本 COHORT_REGISTRY 一致) ───────────────────────────
IMMUNE_ARMS <- list(
  THEN_I  = list(csv = "composite_THEN_I_cohort.csv",  trt_col = "trt_haic_then_i",  label = "HAIC_then_I"),
  THEN_IT = list(csv = "composite_THEN_IT_cohort.csv", trt_col = "trt_haic_then_it", label = "HAIC_then_I+T"),
  I_CONC  = list(csv = "composite_I_CONC_cohort.csv",  trt_col = "trt_haic_i_conc",  label = "HAIC+I_concurrent"),
  IT_CONC = list(csv = "composite_IT_CONC_cohort.csv", trt_col = "trt_haic_it_conc", label = "HAIC+I+T_concurrent")
)

# 倾向评分协变量 (与 01 脚本 run_one_arm 的 ps_vars_full 一致)
PS_VARS <- c("albi_bl", "inr", "plt",
             "tumor_max_diameter_cm", "tumor_count_enc",
             "pvtt_grade", "hvtt_binary", "ivc_ra_binary", "ascites_score_enc",
             "log_afp_bl", "log_pivka_bl",
             "metastasis_binary", "lymph_node_binary",
             "neut_bl", "lymph_bl", "mono_bl")

TIMEPOINTS <- list(
  baseline = list(nlr = "nlr_bl",     plr = "plr_bl"),
  pre_it   = list(nlr = "nlr_pre_it", plr = "plr_pre_it")
)
TIMESCALES <- list(
  total_os = list(time = "os_months"),
  landmark = list(time = "os_lm")
)

MIN_EVENTS <- 20L

# ── IPTW (复制自 01 脚本 compute_iptw) ────────────────────────────────────────
compute_iptw <- function(df_input, trt_col, ps_vars_base) {
  ps_use <- ps_vars_base[ps_vars_base %in% names(df_input)]
  ps_use <- ps_use[sapply(ps_use, function(v) sd(df_input[[v]], na.rm = TRUE) > 0)]
  df_cc <- df_input[complete.cases(df_input[, ps_use, drop = FALSE]), ]
  if (nrow(df_cc) < 20) return(df_cc[0, , drop = FALSE])
  X_sc <- scale(as.matrix(df_cc[, ps_use, drop = FALSE]))
  y    <- df_cc[[trt_col]]
  cv_fit  <- cv.glmnet(X_sc, y, family = "binomial", alpha = 0, nfolds = 5)
  ps_prob <- as.numeric(predict(cv_fit, newx = X_sc, s = "lambda.min", type = "response"))
  ps_prob <- pmin(pmax(ps_prob, 0.05), 0.95)
  p_treat <- mean(y)
  df_cc$sw <- ifelse(df_cc[[trt_col]] == 1, p_treat / ps_prob, (1 - p_treat) / (1 - ps_prob))
  df_cc
}

# ── 工具: 从 coxph 取某交互项的 beta/se/HR/CI/p (se 自动用 robust vcov 若 robust=T) ─
get_term <- function(fit, term) {
  b  <- coef(fit)[term]
  se <- sqrt(diag(vcov(fit)))[term]
  z  <- b / se
  list(beta = unname(b), se = unname(se), hr = unname(exp(b)),
       lo = unname(exp(b - 1.96 * se)), hi = unname(exp(b + 1.96 * se)),
       p  = unname(2 * pnorm(-abs(z))))
}

# ── 工具: 手算 VIF (相关矩阵求逆的对角线) ─────────────────────────────────────
vif_manual <- function(X) {
  cc <- tryCatch(cor(X), error = function(e) NULL)
  if (is.null(cc)) return(setNames(rep(NA_real_, ncol(X)), colnames(X)))
  iv <- tryCatch(solve(cc), error = function(e) NULL)
  if (is.null(iv)) return(setNames(rep(NA_real_, ncol(X)), colnames(X)))
  setNames(diag(iv), colnames(X))
}

bic_cox <- function(fit) {
  ll <- fit$loglik[length(fit$loglik)]
  k  <- length(coef(fit))
  nev <- fit$nevent
  -2 * ll + log(nev) * k
}

# ── 累积容器 ─────────────────────────────────────────────────────────────────
ROWS_INT  <- list()  # 单独 vs 联合交互 + 衰减
ROWS_COL  <- list()  # 共线性
ROWS_LRT  <- list()  # LRT / robust Wald
ROWS_FIT  <- list()  # AIC/BIC/C-index
ROWS_RCS  <- list()  # RCS 敏感性

# ── 核心: 对 (arm, timescale, timepoint) 跑一格 ───────────────────────────────
run_cell <- function(arm_key, arm, df_arm, ts_key, time_col, tp_key, tp) {
  nlr_col <- tp$nlr; plr_col <- tp$plr
  need <- c("death_status", arm$trt_col, time_col, nlr_col, plr_col)
  if (!all(need %in% names(df_arm))) {
    cat(sprintf("  [SKIP] %s | %s | %s : 缺少列\n", arm_key, ts_key, tp_key)); return(invisible())
  }

  # IPTW 在 ps-var 完整子集上计算
  d <- compute_iptw(df_arm, arm$trt_col, PS_VARS)
  if (nrow(d) == 0) { cat(sprintf("  [SKIP] %s|%s|%s: IPTW 失败\n", arm_key, ts_key, tp_key)); return(invisible()) }

  # 统一行集: 标记物 + 生存非缺失
  d$trt    <- d[[arm$trt_col]]
  d$time   <- d[[time_col]]
  d$status <- d$death_status
  d$nlr    <- d[[nlr_col]]
  d$plr    <- d[[plr_col]]
  d <- d[!is.na(d$time) & d$time > 0 & !is.na(d$status) &
         !is.na(d$nlr) & !is.na(d$plr) & !is.na(d$trt), ]
  nev <- sum(d$status == 1)
  if (nrow(d) < 40 || nev < MIN_EVENTS) {
    cat(sprintf("  [SKIP] %s|%s|%s: n=%d events=%d 不足\n", arm_key, ts_key, tp_key, nrow(d), nev))
    return(invisible())
  }
  # 按 SD 标准化 (per-SD HR)
  d$nlr_z <- as.numeric(scale(d$nlr))
  d$plr_z <- as.numeric(scale(d$plr))

  tag <- function(...) data.frame(arm = arm_key, timescale = ts_key, timepoint = tp_key, ...,
                                  stringsAsFactors = FALSE)
  cat(sprintf("  [RUN ] %s | %s | %s : n=%d events=%d\n", arm_key, ts_key, tp_key, nrow(d), nev))

  # ---- (1) 共线性 ----
  rpe <- cor(d$nlr_z, d$plr_z, method = "pearson")
  rsp <- cor(d$nlr_z, d$plr_z, method = "spearman")
  int_nlr <- d$trt * d$nlr_z; int_plr <- d$trt * d$plr_z
  rint <- cor(int_nlr, int_plr)
  Xd <- cbind(trt = d$trt, nlr_z = d$nlr_z, plr_z = d$plr_z,
              `trt:nlr_z` = int_nlr, `trt:plr_z` = int_plr)
  vifs <- vif_manual(Xd)
  ROWS_COL[[length(ROWS_COL) + 1]] <<- tag(
    r_pearson = rpe, r_spearman = rsp, r_interaction_terms = rint,
    vif_trt_nlr = unname(vifs["trt:nlr_z"]), vif_trt_plr = unname(vifs["trt:plr_z"]))

  # ---- 拟合: 加权(主) + 未加权(敏感性), 同一行集 ----
  for (wt in c("iptw", "unweighted")) {
    use_w <- if (wt == "iptw") d$sw else NULL
    rob   <- (wt == "iptw")
    f_nlr   <- coxph(Surv(time, status) ~ trt * nlr_z,                data = d, weights = use_w, robust = rob)
    f_plr   <- coxph(Surv(time, status) ~ trt * plr_z,                data = d, weights = use_w, robust = rob)
    f_joint <- coxph(Surv(time, status) ~ trt * nlr_z + trt * plr_z,  data = d, weights = use_w, robust = rob)

    iu <- get_term(f_nlr,   "trt:nlr_z"); ij_n <- get_term(f_joint, "trt:nlr_z")
    pu <- get_term(f_plr,   "trt:plr_z"); ij_p <- get_term(f_joint, "trt:plr_z")
    att_n <- (iu$beta - ij_n$beta) / iu$beta * 100
    att_p <- (pu$beta - ij_p$beta) / pu$beta * 100

    push_int <- function(marker, only, joint, att) {
      ROWS_INT[[length(ROWS_INT) + 1]] <<- rbind(
        tag(weighting = wt, marker = marker, model = paste0(marker, "_only"),
            beta = only$beta, se = only$se, hr = only$hr, lo = only$lo, hi = only$hi,
            p = only$p, attenuation_pct = NA_real_),
        tag(weighting = wt, marker = marker, model = "JOINT",
            beta = joint$beta, se = joint$se, hr = joint$hr, lo = joint$lo, hi = joint$hi,
            p = joint$p, attenuation_pct = att))
    }
    push_int("NLR", iu, ij_n, att_n)
    push_int("PLR", pu, ij_p, att_p)

    # ---- (3) 判别: C-index (两种) + AIC/BIC (仅未加权有效) ----
    cidx <- function(f) tryCatch(unname(concordance(f)$concordance), error = function(e) NA_real_)
    aic_v <- if (wt == "unweighted") AIC(f_nlr) else NA_real_
    for (mr in list(c("NLR_only", "f_nlr"), c("PLR_only", "f_plr"), c("JOINT", "f_joint"))) {
      f <- get(mr[2])
      ROWS_FIT[[length(ROWS_FIT) + 1]] <<- tag(
        weighting = wt, model = mr[1],
        aic = if (wt == "unweighted") AIC(f) else NA_real_,
        bic = if (wt == "unweighted") bic_cox(f) else NA_real_,
        cindex = cidx(f))
    }

    # ---- (2) 增量交互检验 ----
    if (wt == "unweighted") {
      # 有效似然 → LRT (相互调整双主效应, 仅加单一交互, 1 df)
      f_base_keepNLRint <- coxph(Surv(time, status) ~ trt + nlr_z + plr_z + trt:nlr_z, data = d)
      f_base_keepPLRint <- coxph(Surv(time, status) ~ trt + nlr_z + plr_z + trt:plr_z, data = d)
      f_full <- coxph(Surv(time, status) ~ trt + nlr_z + plr_z + trt:nlr_z + trt:plr_z, data = d)
      a_plr <- anova(f_base_keepNLRint, f_full)  # PLR×trt 的增量
      a_nlr <- anova(f_base_keepPLRint, f_full)  # NLR×trt 的增量
      ROWS_LRT[[length(ROWS_LRT) + 1]] <<- rbind(
        tag(test = "PLRxtrt_incremental_over_NLR", method = "LRT_unweighted",
            statistic = a_plr$Chisq[2], df = a_plr$Df[2], p = a_plr$`Pr(>|Chi|)`[2]),
        tag(test = "NLRxtrt_incremental_over_PLR", method = "LRT_unweighted",
            statistic = a_nlr$Chisq[2], df = a_nlr$Df[2], p = a_nlr$`Pr(>|Chi|)`[2]))
    } else {
      # 加权伪似然 → LRT 不成立, 用联合模型中该交互项的 robust Wald
      ROWS_LRT[[length(ROWS_LRT) + 1]] <<- rbind(
        tag(test = "PLRxtrt_incremental_over_NLR", method = "robust_Wald_iptw",
            statistic = (ij_p$beta / ij_p$se)^2, df = 1, p = ij_p$p),
        tag(test = "NLRxtrt_incremental_over_PLR", method = "robust_Wald_iptw",
            statistic = (ij_n$beta / ij_n$se)^2, df = 1, p = ij_n$p))
    }
  }

  # ---- RCS 敏感性 (加权联合非线性模型) ----
  tryCatch({
    dd <- datadist(d[, c("trt", "nlr", "plr")]); options(datadist = dd)
    f_rcs <- cph(Surv(time, status) ~ trt * rcs(nlr, 3) + trt * rcs(plr, 3),
                 data = d, weights = d$sw, x = TRUE, y = TRUE)
    a <- anova(f_rcs); rn <- rownames(a)
    pcol <- if ("P" %in% colnames(a)) "P" else ncol(a)
    get_p <- function(pat) { i <- grep(pat, rn); if (length(i)) as.numeric(a[i[1], pcol]) else NA_real_ }
    ROWS_RCS[[length(ROWS_RCS) + 1]] <<- rbind(
      tag(marker = "NLR",
          int_overall_p = get_p("^trt \\* nlr .*Factor\\+Higher Order"),
          nonlinear_int_p = get_p("Nonlinear Interaction.*nlr")),
      tag(marker = "PLR",
          int_overall_p = get_p("^trt \\* plr .*Factor\\+Higher Order"),
          nonlinear_int_p = get_p("Nonlinear Interaction.*plr")))
  }, error = function(e) cat("    RCS 敏感性失败:", conditionMessage(e), "\n"))
}

# ── 主循环 ───────────────────────────────────────────────────────────────────
cat("SCRIPT_DIR :", SCRIPT_DIR, "\nOUT_ROOT   :", OUT_ROOT, "\n\n")
for (arm_key in names(IMMUNE_ARMS)) {
  arm <- IMMUNE_ARMS[[arm_key]]
  csv <- file.path(RCS_COHORT_DIR, arm$csv)
  if (!file.exists(csv)) { cat("数据缺失:", csv, "- SKIP\n"); next }
  df0 <- read.csv(csv, stringsAsFactors = FALSE)
  if (!"os_lm" %in% names(df0)) df0$os_lm <- df0$os_months - 42 / 30.44
  cat(strrep("#", 64), "\n# ARM:", arm_key, "(", arm$label, ") nrow =", nrow(df0), "\n", strrep("#", 64), "\n")
  for (ts_key in names(TIMESCALES)) {
    time_col <- TIMESCALES[[ts_key]]$time
    df_ts <- df0[!is.na(df0[[time_col]]) & df0[[time_col]] > 0, ]
    for (tp_key in names(TIMEPOINTS)) {
      run_cell(arm_key, arm, df_ts, ts_key, time_col, tp_key, TIMEPOINTS[[tp_key]])
    }
  }
}

# ── 汇总并写出 (全局 + 每 arm) ────────────────────────────────────────────────
bind <- function(L) if (length(L)) do.call(rbind, L) else NULL
TBL <- list(
  indep_interaction_uni_vs_joint = bind(ROWS_INT),
  indep_collinearity             = bind(ROWS_COL),
  indep_lrt                      = bind(ROWS_LRT),
  indep_model_fit                = bind(ROWS_FIT),
  indep_rcs_sensitivity          = bind(ROWS_RCS)
)

# 全局汇总
glob_dir <- file.path(OUT_ROOT, "independence_nlr_plr_ALL")
dir.create(glob_dir, showWarnings = FALSE, recursive = TRUE)
for (nm in names(TBL)) if (!is.null(TBL[[nm]]))
  write.csv(TBL[[nm]], file.path(glob_dir, paste0(nm, ".csv")), row.names = FALSE)
cat("\n全局汇总写入:", glob_dir, "\n")

# 每 arm 子集
for (arm_key in names(IMMUNE_ARMS)) {
  ad <- file.path(OUT_ROOT, arm_key, "independence_nlr_plr")
  any_row <- FALSE
  for (nm in names(TBL)) {
    t <- TBL[[nm]]; if (is.null(t)) next
    sub <- t[t$arm == arm_key, , drop = FALSE]
    if (nrow(sub) == 0) next
    if (!any_row) { dir.create(ad, showWarnings = FALSE, recursive = TRUE); any_row <- TRUE }
    write.csv(sub, file.path(ad, paste0(nm, ".csv")), row.names = FALSE)
  }
  if (any_row) cat("  arm 写入:", ad, "\n")
}

cat("\n=== NLR/PLR 交互独立性分析完成 ===\n")
