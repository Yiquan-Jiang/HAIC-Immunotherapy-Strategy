# 08_tte_ph_panels.R — data for the proportional-hazards figure (eFig_Quality_06) of a TTE cohort
#
# Each clone has one weight per monthly (start, stop] row, so the Schoenfeld residuals, the hazard ratios by period
# and the difference in survival are computed here from R_person_period.csv with the model the engine fits:
#   coxph(Surv(start, stop, event_k) ~ A, weights = sw, cluster = patient_id)
# Usage: Rscript 08_tte_ph_panels.R [<cohort_dir>]   (default: Cohorts A, B, C, D of the paper)
# Writes R_tv_ph_schoenfeld.csv, R_tv_ph_segments.csv and R_tv_ph_dS.csv into each cohort folder.
suppressPackageStartupMessages(library(survival))
args_all <- commandArgs(trailingOnly = FALSE)
fa <- args_all[grepl("^--file=", args_all)]
SCRIPT_DIR <- if (length(fa)) dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/")) else getwd()
.COMMON_DIR <- normalizePath(file.path(SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))
args <- commandArgs(trailingOnly = TRUE)
dirs <- if (length(args)) args[1] else file.path(OUTPUT_DIR, "step3_tte", "IT_RULES_R_cohorts",
  c("cohort_7group_psm02", "cohort_3matched", "cohort_C_ici_t0", "cohort_adaptiveI_vs_triplet"))

run_one <- function(d_dir) {
  pp <- read.csv(file.path(d_dir, "R_person_period.csv"))
  pp$A <- as.integer(pp$arm == "dynamic")
  main <- read.csv(file.path(d_dir, "R_main_results.csv"))

  fit <- coxph(Surv(start, stop, event_k) ~ A, data = pp, weights = sw,
               cluster = patient_id, robust = TRUE)
  stopifnot(abs(exp(coef(fit)) - main$HR) < 1e-6)
  z <- cox.zph(fit)
  stopifnot(abs(z$table["A", "p"] - main$ph_test_p) < 1e-6)
  write.csv(data.frame(time = z$time, resid = z$y[, "A"]),
            file.path(d_dir, "R_tv_ph_schoenfeld.csv"), row.names = FALSE)

  seg <- list(c(0, 6), c(6, 12), c(12, 24), c(24, 36))
  rows <- lapply(seg, function(s) {
    lo <- s[1]; hi <- s[2]
    d <- pp[pp$stop > lo & pp$start < hi, ]
    d$start2 <- pmax(d$start, lo); d$stop2 <- pmin(d$stop, hi)
    d$ev <- as.integer(d$event_k == 1 & d$stop <= hi)
    n_ev <- sum(d$ev)
    if (n_ev < 5) return(data.frame(lo = lo, hi = hi, HR = NA, HR_lo = NA, HR_hi = NA, events = n_ev))
    f <- coxph(Surv(start2, stop2, ev) ~ A, data = d, weights = sw,
               cluster = patient_id, robust = TRUE)
    ci <- summary(f)$conf.int
    data.frame(lo = lo, hi = hi, HR = ci[1, 1], HR_lo = ci[1, 3], HR_hi = ci[1, 4], events = n_ev)
  })
  write.csv(do.call(rbind, rows), file.path(d_dir, "R_tv_ph_segments.csv"), row.names = FALSE)

  # Weighted KM difference on a grid; patient-level bootstrap with the weights held fixed
  #
  t_grid <- seq(0, 36, by = 0.5)
  km_on_grid <- function(d) {
    f <- survfit(Surv(start, stop, event_k) ~ 1, data = d, weights = sw)
    summary(f, times = t_grid, extend = TRUE)$surv
  }
  delta <- function(d) km_on_grid(d[d$arm == "dynamic", ]) - km_on_grid(d[d$arm == "early_combo", ])
  d0 <- delta(pp)
  set.seed(42)
  ids <- unique(pp$patient_id)
  by_id <- split(seq_len(nrow(pp)), pp$patient_id)
  B <- 200
  boot <- matrix(NA_real_, B, length(t_grid))
  for (b in seq_len(B)) {
    s <- sample(ids, length(ids), replace = TRUE)
    idx <- unlist(by_id[s], use.names = FALSE)
    rep_id <- rep(seq_along(s), times = lengths(by_id[s]))
    d <- pp[idx, ]
    d$patient_id <- paste(d$patient_id, rep_id)
    boot[b, ] <- delta(d)
  }
  write.csv(data.frame(t = t_grid, delta = d0,
                       ci_lo = apply(boot, 2, quantile, 0.025, na.rm = TRUE),
                       ci_hi = apply(boot, 2, quantile, 0.975, na.rm = TRUE)),
            file.path(d_dir, "R_tv_ph_dS.csv"), row.names = FALSE)
  cat(sprintf("%s: HR %.3f, PH p %.3f, segments ok\n", basename(d_dir), exp(coef(fit)), z$table["A", "p"]))
}
for (d in dirs) run_one(d)
