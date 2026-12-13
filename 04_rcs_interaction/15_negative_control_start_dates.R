#!/usr/bin/env Rscript
# 15_negative_control_start_dates.R
#
# Negative control for the two biomarker x treatment interaction analyses. Artificial start dates,
# drawn from the observed ICI start dates, are assigned at random to patients who received HAIC
# alone. None of them received ICI, so no interaction exists and an analysis without bias should
# give P < .05 in about 5% of repetitions.
#
#   spline    the IPTW restricted-cubic-spline model of 12_publication_panels_iptw.R. "Started"
#             patients take their last value in the 30 days before the artificial date; the others keep
#             the mean of all their measurements, as HAIC-alone patients do in that analysis.
#   matched   the decision-date matching of 14_decision_date_matching.R
#
# Output (output/step1_rcs_interaction/decision_date_matching/):
#   negative_control_summary.csv   share of repetitions with P < .05 per marker, next to the observed
#                                  spline estimate and how often the artificial data exceed it
#
# Environment: NEG_CONTROL_REPS (default 200), NEG_CONTROL_CORES (default: all but one)

suppressPackageStartupMessages({ library(parallel); library(glmnet) })
args_all <- commandArgs(trailingOnly = FALSE)
fa <- args_all[grepl("^--file=", args_all)]
SCRIPT_DIR <- if (length(fa)) dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/")) else getwd()
.COMMON_DIR <- normalizePath(file.path(SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))
source(file.path(SCRIPT_DIR, "decision_date_functions.R"))

REPS  <- as.integer(Sys.getenv("NEG_CONTROL_REPS", "200"))
CORES <- as.integer(Sys.getenv("NEG_CONTROL_CORES", max(1L, detectCores() - 1L)))
OUT <- file.path(OUTPUT_DIR, "step1_rcs_interaction", "decision_date_matching")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

x <- load_all()
p <- x$p

# n artificial starts: each date goes to a randomly chosen patient still alive on that day who has
# every laboratory item in the preceding 30 days
draw_starts <- function(ids, dates, n) {
  start <- numeric(0)
  for (t in sample(dates, n, replace = TRUE)) {
    pool <- setdiff(ids[p[ids, "os_days"] > t], names(start))
    for (id in pool[sample.int(length(pool))]) if (!anyNA(last_values(x$labs, id, t))) { start[id] <- t; break }
  }
  start
}
observed_starts <- function(group) {
  s <- round(p$start[p$main_group %in% group])
  s[is.finite(s) & s > 0 & s <= HORIZON_DAYS]
}

# ---- spline model (same covariates, weights and knots as script 12) ------------------------------
PS_VARS <- c("albi_bl", "inr", "plt", "tumor_max_diameter_cm", "tumor_count_enc", "pvtt_grade", "hvtt_binary",
             "ivc_ra_binary", "ascites_score_enc", "log_afp_bl", "log_pivka_bl", "metastasis_binary",
             "lymph_node_binary", "neut_bl", "lymph_bl", "mono_bl",
             "afp_pre_it", "pivka_pre_it", "albi_pre_it", "neut_pre_it", "ast_pre_it", "alt_pre_it",
             "afp_change_pre_it", "pivka_change_pre_it")
SPLINE_MARKERS <- setdiff(names(MARKERS), c("burden", "ratio"))
baseline_column <- function(m) if (m %in% c("afp", "pivka", "plt")) m else paste0(m, "_bl")

spline_fit <- function(d) {
  d <- d[complete.cases(d[, PS_VARS]), ]
  X <- as.matrix(d[, PS_VARS]); X <- scale(X[, apply(X, 2, sd) > 0])
  ps <- as.numeric(predict(cv.glmnet(X, d$treated, family = "binomial", alpha = 0, nfolds = 5), X,
                           s = "lambda.min", type = "response"))
  ps <- pmin(pmax(ps, 0.05), 0.95)
  d$w <- ifelse(d$treated == 1, mean(d$treated) / ps, (1 - mean(d$treated)) / (1 - ps))
  sapply(SPLINE_MARKERS, function(m) {
    z <- d[is.finite(d[[paste0(m, "_change_pre_it")]]), ]
    z$x <- z[[paste0(m, "_change_pre_it")]]
    assign("dd", datadist(z[, c("treated", "x")]), envir = globalenv()); options(datadist = "dd")
    f <- cph(Surv(os_months, death_status) ~ treated * rcs(x, 3), z, weights = w, x = TRUE, y = TRUE)
    a <- anova(f)
    q <- unname(quantile(z$x, c(0.1, 0.9)))
    lp <- function(t) predict(f, data.frame(treated = t, x = q), type = "lp")
    log_hr <- as.numeric(lp(1) - lp(0))
    # log ratio > 0: HR lower (larger apparent benefit) where the marker declined less
    c(p = a[grep("^treated \\* x", rownames(a))[1], "P"], log_ratio = log_hr[1] - log_hr[2])
  })
}

spline_control <- function(cohort, group) {
  d <- read.csv(file.path(RCS_COHORT_DIR, paste0("composite_", cohort, "_cohort.csv")), stringsAsFactors = FALSE)
  d$patient_id <- as.character(d$patient_id); rownames(d) <- d$patient_id
  d$treated <- +(d$main_group != "HAIC_alone")
  set.seed(42); observed <- spline_fit(d)
  alone <- d[d$treated == 0, ]
  dates <- observed_starts(group)
  reps <- mclapply(seq_len(REPS), function(s) tryCatch({
    set.seed(s)
    start <- draw_starts(alone$patient_id, dates, length(dates))
    e <- alone
    for (id in names(start)) {
      now <- marker_values(last_values(x$labs, id, start[[id]]))
      for (m in SPLINE_MARKERS) {
        b <- e[id, baseline_column(m)]
        e[id, paste0(m, "_pre_it")] <- now[[m]]
        e[id, paste0(m, "_change_pre_it")] <- (now[[m]] - b) / abs(b) * 100
      }
      e[id, "treated"] <- 1
    }
    spline_fit(e)
  }, error = function(err) NULL), mc.cores = CORES)
  reps <- Filter(is.matrix, reps)
  pv <- sapply(reps, function(r) r["p", ]); lr <- sapply(reps, function(r) r["log_ratio", ])
  data.frame(design = "spline", comparison = cohort, marker = SPLINE_MARKERS, repetitions = length(reps),
             share_p_below_05 = rowMeans(pv < 0.05, na.rm = TRUE), median_hr_ratio = exp(apply(lr, 1, median, na.rm = TRUE)),
             observed_p = observed["p", ], observed_hr_ratio = exp(observed["log_ratio", ]),
             share_exceeding_observed_ratio = rowMeans(lr >= observed["log_ratio", ], na.rm = TRUE))
}

# ---- decision-date matching ----------------------------------------------------------------------
matched_control <- function(markers = names(CUTPOINTS)) {
  alone <- p[p$main_group == "HAIC_alone", ]
  dates <- observed_starts(c("HAIC_then_I", "HAIC_then_I+T"))
  covs <- names(x$covariates)
  reps <- mclapply(seq_len(REPS), function(s) tryCatch({
    set.seed(s)
    f <- draw_starts(alone$patient_id, dates, length(dates))
    start <- setNames(rep(Inf, nrow(alone)), alone$patient_id); start[names(f)] <- f
    d <- build_risk_sets(alone, x$labs, x$haic, x$baseline, x$covariates, names(f), start)
    sapply(markers, function(m) analyse_marker(d, m, "change", covs)$row[c("interaction_per_sd_p", "interaction_per_sd_hr", "overall_hr")])
  }, error = function(err) NULL), mc.cores = CORES)
  reps <- Filter(is.matrix, reps)
  g <- function(i) sapply(reps, function(r) r[i, ])
  data.frame(design = "matched", comparison = "pooled", marker = markers, repetitions = length(reps),
             share_p_below_05 = rowMeans(g(1) < 0.05), median_hr_ratio = apply(g(2), 1, median),
             median_overall_hr = apply(g(3), 1, median))
}

a <- rbind(spline_control("THEN_I", "HAIC_then_I"), spline_control("THEN_IT", "HAIC_then_I+T"))
a$median_overall_hr <- NA
b <- matched_control()
b[setdiff(names(a), names(b))] <- NA
res <- rbind(a, b[, names(a)])
write.csv(res, file.path(OUT, "negative_control_summary.csv"), row.names = FALSE)
print(res, digits = 2, row.names = FALSE)
