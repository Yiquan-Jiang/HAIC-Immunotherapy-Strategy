#!/usr/bin/env Rscript
# 14_decision_date_matching.R
#
# Biomarker x treatment interaction for adding ICI-based therapy after induction HAIC, with both
# groups measured at the same decision date.
#
# Design: each patient who starts deferred ICI-based therapy on day t is compared with patients
# who on day t are alive and have not started any systemic therapy. Biomarkers are read by one
# rule in both groups: the patient's own last value in the 30 days up to and including day t.
#
# Inputs (workspace; see common/paths.R)
#   rcs_cohorts/composite_{THEN_I,THEN_IT,THEN_T}_cohort.csv   cohort tables (scripts 04 and 05)
#   data/analysis_ready_8group.csv                             baseline covariates
#   data/tidy_data/HAIC_NO_TACE_4_TIDY_baseline.csv            first HAIC and treatment start dates
#   data/labs_long.csv         patient_sn, lab_date, item, value
#   data/treatments_long.csv   patient_id, start_date, has_haic (one row per treatment episode)
#
#   exact matching   number of HAIC cycles before the decision date; alive and untreated on that date
#   calipers         propensity score (overlap-weighting covariates + marker) and the marker itself
#   ratio            up to 1:4, controls weighted 1/k
#   outcome          OS from the decision date; controls censored when they start systemic therapy
#   model            weighted Cox, adjusted for ALBI and neutrophils on the decision date,
#                    stratified by regimen, robust variance clustered by patient
#
# Outputs (output/step1_rcs_interaction/decision_date_matching/):
#   decision_date_results.csv      every marker x state (change, decision-date value, baseline)
#   decision_date_sensitivity.csv  AFP, PIVKA-II and PLR change under alternative specifications
#   decision_date_balance.csv      standardized mean differences after matching

args_all <- commandArgs(trailingOnly = FALSE)
fa <- args_all[grepl("^--file=", args_all)]
SCRIPT_DIR <- if (length(fa)) dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/")) else getwd()
.COMMON_DIR <- normalizePath(file.path(SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))

suppressPackageStartupMessages({ library(survival); library(rms) })

WINDOW_DAYS  <- 30        # look-back for baseline and decision-date values
HORIZON_DAYS <- 1096      # starts later than 3 years are not analysed (OS horizon, 3 years)
DAYS_PER_MONTH <- 30.44
LAB_ITEMS <- c("afp", "pivka", "plt", "lymph", "neut", "ast", "alt", "tbil", "alb", "mono")

# marker -> laboratory items it is built from
MARKERS <- list(
  afp = "afp", pivka = "pivka", burden = c("afp", "pivka"), ratio = c("afp", "pivka"),
  albi = c("tbil", "alb"), alb = "alb", tbil = "tbil", alt = "alt", ast = "ast",
  nlr = c("neut", "lymph"), plr = c("plt", "lymph"), sii = c("plt", "neut", "lymph"),
  piv = c("mono", "plt", "neut", "lymph"), neut = "neut", lymph = "lymph", mono = "mono", plt = "plt")

# Percentage changes at which the spline hazard-ratio curve crosses 1 (script 12)
CUTPOINTS <- list(afp   = c(ICI = -68.1, ICI_AAT = -45.0),
                  pivka = c(ICI = -69.9, ICI_AAT = -63.7),
                  plr   = c(ICI = -38.6, ICI_AAT = -22.9))

# ---- data ---------------------------------------------------------------------------------------

marker_values <- function(lab) {            # lab: matrix/data frame with one column per LAB_ITEMS
  lab <- as.data.frame(lab)
  with(lab, data.frame(
    afp, pivka,
    burden = log10(pmax(afp, 1) * pmax(pivka, 1)), ratio = log10(pmax(afp, 1) / pmax(pivka, 1)),
    albi = 0.66 * log10(tbil) - 0.085 * alb, alb, tbil, alt, ast,
    nlr = neut / lymph, plr = plt / lymph, sii = plt * neut / lymph, piv = mono * plt * neut / lymph,
    neut, lymph, mono, plt))
}

# log10 scale, so that a difference from baseline is a log ratio; ALBI and the two composites are
# already on a log scale
to_log <- function(marker, v) {
  if (marker %in% c("albi", "burden", "ratio")) return(v)
  log10(pmax(v, if (marker %in% c("afp", "pivka")) 1 else 0.01))
}

load_patients <- function() {
  read_cohort <- function(k) {
    d <- read.csv(file.path(RCS_COHORT_DIR, paste0("composite_", k, "_cohort.csv")), stringsAsFactors = FALSE)
    d[, c("patient_id", "main_group", "first_it_date", "os_months", "death_status")]
  }
  p <- do.call(rbind, lapply(c("THEN_I", "THEN_IT", "THEN_T"), read_cohort))
  p$patient_id <- as.character(p$patient_id)
  p <- p[!duplicated(p$patient_id), ]
  rownames(p) <- p$patient_id

  b <- read.csv(file.path(TIDY_DIR, "HAIC_NO_TACE_4_TIDY_baseline.csv"), stringsAsFactors = FALSE)
  m <- match(p$patient_id, b$patient_id)
  p$first_haic <- as.Date(b$first_haic_date[m])
  p$year <- as.integer(format(p$first_haic, "%Y"))
  p$os_days <- p$os_months * DAYS_PER_MONTH
  # day on which the first systemic agent (ICI or antiangiogenic) started; Inf = never
  p$start <- pmin(as.numeric(as.Date(p$first_it_date) - p$first_haic),
                  b$days_haic_to_immune[m], b$days_haic_to_target[m], na.rm = TRUE)
  p$start[p$main_group == "HAIC_alone"] <- Inf
  stopifnot(!anyNA(p$start))
  p
}

# baseline covariates: the set used for overlap weighting (01_survival_comparison/07)
load_covariates <- function() {
  r <- read.csv(file.path(DATA_DIR, "analysis_ready_8group.csv"), stringsAsFactors = FALSE)
  r <- r[!duplicated(r$patient_id), ]
  log1 <- function(x) log10(pmax(x, 0.01) + 1)
  with(r, data.frame(
    afp_20_400 = +(afp >= 20 & afp < 400), afp_ge400 = +(afp >= 400), pivka_log = log1(pivka),
    tumor_gt10cm = +(tumor_max_diameter_cm > 10), tumor_gt3 = +(tumor_count_category == ">3"),
    pvtt_vp12 = +(pvtt_classification == "Vp1/2"), pvtt_vp34 = +(pvtt_classification == "Vp3/4"),
    hvtt = +(hvtt == "Yes"), ivc_ra = +(ivc_or_ra_thrombus == "Yes"),
    extrahepatic = +(distant_metastasis == "Yes"), lymph_node = +(lymph_node_metastasis == "Yes"),
    ascites = +(ascites != "Absent"), albi_grade_2_3 = +(as.integer(albi_grade) >= 2),
    tbil_log = log1(tbil), alb_bl = alb, plt_bl = plt, age = age,
    diameter = tumor_max_diameter_cm, nlr_bl = nlr, varices = +(varices == "Yes"),
    row.names = as.character(patient_id)))
}

load_labs <- function(p) {                  # item -> patient -> (day, value), day 0 = first HAIC
  l <- read.csv(file.path(DATA_DIR, "labs_long.csv"), stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
  l <- l[l$item %in% LAB_ITEMS & l$patient_sn %in% p$patient_id & !is.na(l$value), ]
  l$day <- as.integer(as.Date(l$lab_date) - p[l$patient_sn, "first_haic"])
  l <- l[order(l$patient_sn, l$item, l$day), ]
  lapply(split(l, l$item), function(x) split(x[, c("day", "value")], x$patient_sn))
}

load_haic_days <- function(p) {
  h <- read.csv(file.path(DATA_DIR, "treatments_long.csv"), stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
  h <- h[h$has_haic == 1 & h$patient_id %in% p$patient_id, ]
  h$day <- as.integer(as.Date(h$start_date) - p[h$patient_id, "first_haic"])
  h <- unique(h[h$day >= 0, c("patient_id", "day")])
  split(h$day, h$patient_id)
}

# last value of every item in the WINDOW_DAYS up to and including `day` (one row per patient)
last_values <- function(labs, ids, day) {
  one <- function(item, id) {
    z <- labs[[item]][[id]]
    if (is.null(z)) return(NA_real_)
    j <- findInterval(day, z$day)
    if (j == 0 || z$day[j] < day - WINDOW_DAYS) NA_real_ else z$value[j]
  }
  out <- vapply(LAB_ITEMS, function(i) vapply(ids, one, 0, item = i), numeric(length(ids)))
  matrix(out, length(ids), dimnames = list(ids, LAB_ITEMS))
}

cycles_before <- function(haic, ids, day) vapply(ids, function(id) sum(haic[[id]] < day), 0)

# One set per started patient: the patient plus everyone alive, untreated and with the same number
# of HAIC cycles on the start day.
build_risk_sets <- function(p, labs, haic, baseline, covariates, starters) {
  os <- setNames(p$os_days, p$patient_id)
  start <- setNames(p$start, p$patient_id)
  sets <- lapply(starters, function(id) {
    t <- start[[id]]
    pool <- p$patient_id[p$patient_id != id & os > t & start[p$patient_id] > t]
    pool <- pool[cycles_before(haic, pool, t) == cycles_before(haic, id, t)]
    if (!length(pool)) return(NULL)
    ids <- c(id, pool)
    end <- ifelse(ids == id, os[ids], pmin(os[ids], start[ids]))     # controls leave when they start
    now <- marker_values(last_values(labs, ids, t))
    d <- data.frame(set = id, patient_id = ids, treated = +(ids == id), day = t,
                    regimen = if (p[id, "main_group"] == "HAIC_then_I+T") "ICI_AAT" else "ICI",
                    year = p[ids, "year"], time = (end - t) / DAYS_PER_MONTH,
                    event = +(p[ids, "death_status"] == 1 & (ids == id | os[ids] <= start[ids])),
                    albi_now = now$albi, neut_now = log10(pmax(now$neut, 0.01)))
    for (m in names(MARKERS)) {
      d[[paste0("baseline_", m)]] <- to_log(m, baseline[ids, m])
      d[[paste0("decision_", m)]] <- to_log(m, now[[m]])
      d[[paste0("change_", m)]] <- d[[paste0("decision_", m)]] - d[[paste0("baseline_", m)]]
    }
    cbind(d, covariates[ids, ])
  })
  d <- do.call(rbind, sets)
  rownames(d) <- NULL
  d
}

# ---- matching -----------------------------------------------------------------------------------

keep_complete_sets <- function(d) d[d$set %in% d$set[d$treated == 1] & d$set %in% d$set[d$treated == 0], ]

# 1:ratio matching within each set: propensity score from a conditional (set-stratified) ridge
# logistic model, caliper 0.25 SD on the score and 0.25 SD on the marker itself.
match_sets <- function(d, exposure, covariate_names, ratio = 4, caliper = 0.25) {
  v <- c(covariate_names, exposure, "neut_now", "albi_now")
  d <- d[rowSums(!is.finite(as.matrix(d[, v]))) == 0 & d$time > 0, ]
  d <- keep_complete_sets(d)

  x <- sapply(c(covariate_names, exposure), function(k) {
    q <- quantile(d[[k]], c(0.01, 0.99)); pmin(pmax(d[[k]], q[1]), q[2]) })
  x <- scale(x[, apply(x, 2, sd) > 1e-9])
  ps <- coxph(Surv(rep(1, nrow(x)), d$treated) ~ ridge(x, theta = 3, scale = FALSE) + strata(d$set), method = "breslow")
  score <- drop(x %*% coef(ps))
  max_score <- caliper * sd(score[d$treated == 1])
  max_marker <- caliper * sd(d[[exposure]][d$treated == 1])

  matched <- lapply(split(seq_len(nrow(d)), d$set), function(i) {
    a <- i[d$treated[i] == 1]
    b <- i[d$treated[i] == 0]
    ds <- (score[b] - score[a]) / max_score
    dm <- (d[[exposure]][b] - d[[exposure]][a]) / max_marker
    ok <- abs(ds) <= 1 & abs(dm) <= 1
    if (!any(ok)) return(NULL)
    b <- b[ok][order(ds[ok]^2 + dm[ok]^2)]
    b <- b[seq_len(min(ratio, length(b)))]
    cbind(d[c(a, b), ], weight = c(1, rep(1 / length(b), length(b))))
  })
  do.call(rbind, matched)
}

balance <- function(x, vars) {              # standardized mean differences, treated-group SD
  a <- x$treated == 1
  vapply(vars, function(v) (mean(x[[v]][a]) - weighted.mean(x[[v]][!a], x$weight[!a])) / sd(x[[v]][a]), 0)
}

# ---- outcome models -----------------------------------------------------------------------------

# Weighted Cox model from the start day, adjusted for ALBI and neutrophils on that day, baseline
# hazard stratified by regimen, robust variance clustered by patient (controls can be re-used).
analyse_marker <- function(d, marker, state = "change", covariate_names, ratio = 4, cutpoint = NULL) {
  exposure <- paste0(state, "_", marker)
  x <- match_sets(d, exposure, covariate_names, ratio)
  a <- x$treated == 1
  x$z <- x[[exposure]] / sd(x[[exposure]][a])
  # the marker under study is not adjusted for itself
  adjust <- c(if (marker != "albi") "albi_now", if (marker != "neut") "neut_now",
              if (length(unique(x$regimen)) > 1) "strata(regimen)")
  fit <- function(terms, data) coxph(reformulate(c(terms, adjust), "Surv(time, event)"), data,
                                     weights = weight, cluster = patient_id)
  hr <- function(f, term) {
    s <- summary(f)
    c(hr = s$conf.int[term, 1], lo = s$conf.int[term, 3], hi = s$conf.int[term, 4], p = s$coefficients[term, "Pr(>|z|)"])
  }

  overall <- hr(fit("treated", x), "treated")
  linear <- fit(c("treated", "z", "treated:z"), x)
  interaction <- hr(linear, grep("treated:z", names(coef(linear)), value = TRUE))

  knots <- rcspline.eval(x$z, nk = 3, knots.only = TRUE)
  basis <- rcspline.eval(x$z, knots = knots, inclx = TRUE)
  x$z1 <- basis[, 1]; x$z2 <- basis[, 2]
  f <- fit(c("treated", "z1", "z2", "treated:z1", "treated:z2"), x)
  j <- grep("^treated:z", names(coef(f)))
  p_spline <- tryCatch(pchisq(drop(t(coef(f)[j]) %*% solve(vcov(f)[j, j], coef(f)[j])), 2, lower.tail = FALSE),
                       error = function(e) NA_real_)

  # insufficient vs sufficient decline: decision-rule cutpoint where one exists, otherwise the median
  cut <- if (!is.null(cutpoint)) rep(log10(1 + cutpoint / 100), nrow(x))
         else if (state == "change" && marker %in% names(CUTPOINTS)) log10(1 + CUTPOINTS[[marker]][x$regimen] / 100)
         else rep(median(x[[exposure]][a]), nrow(x))
  above <- x[[exposure]] > cut
  stratum <- function(k) {
    y <- x[k, ]
    n <- c(n = sum(y$treated), deaths = sum(y$event[y$treated == 1]))
    if (n["n"] < 8 || n["deaths"] < 3) return(c(hr = NA, lo = NA, hi = NA, p = NA, n))
    c(hr(fit("treated", y), "treated"), n)
  }
  s <- balance(x, c(covariate_names, exposure))
  row <- c(treated = sum(a), treated_deaths = sum(x$event[a]), controls = length(unique(x$patient_id[!a])),
           max_abs_smd = max(abs(s[is.finite(s)])),
           setNames(overall, paste0("overall_", names(overall))),
           setNames(interaction, paste0("interaction_per_sd_", names(interaction))), interaction_p_spline = p_spline,
           {u <- stratum(above); setNames(u, paste0("above_", names(u)))},
           {u <- stratum(!above); setNames(u, paste0("below_", names(u)))})
  list(row = row, balance = balance(x, c(covariate_names, exposure, "albi_now", "neut_now")))
}

load_all <- function() {
  p <- load_patients()
  covariates <- load_covariates()
  stopifnot(p$patient_id %in% rownames(covariates), complete.cases(covariates[p$patient_id, ]))
  labs <- load_labs(p)
  base <- marker_values(last_values(labs, p$patient_id, 0))        # measured baseline only, never imputed
  rownames(base) <- p$patient_id
  list(p = p, covariates = covariates, labs = labs, haic = load_haic_days(p), baseline = base)
}

# ---- analysis -------------------------------------------------------------------------------------

OUT <- file.path(OUTPUT_DIR, "step1_rcs_interaction", "decision_date_matching")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

x <- load_all()
covs <- names(x$covariates)
ok <- x$p$start <= HORIZON_DAYS & x$p$os_days > x$p$start & x$p$main_group %in% c("HAIC_then_I", "HAIC_then_I+T")
d <- build_risk_sets(x$p, x$labs, x$haic, x$baseline, x$covariates, x$p$patient_id[ok])
cat("started deferred ICI-based therapy:", sum(ok), "| candidate rows:", nrow(d), "\n")

results <- NULL; bal <- NULL
for (state in c("change", "decision", "baseline")) for (m in names(MARKERS)) {
  r <- analyse_marker(d, m, state, covs)
  results <- rbind(results, data.frame(state = state, marker = m, t(r$row)))
  bal <- rbind(bal, data.frame(state = state, marker = m, covariate = names(r$balance), smd = unname(r$balance)))
}
# Benjamini-Hochberg within each state
results$interaction_q <- ave(results$interaction_per_sd_p, results$state, FUN = function(p) p.adjust(p, "BH"))
write.csv(results, file.path(OUT, "decision_date_results.csv"), row.names = FALSE)
write.csv(bal, file.path(OUT, "decision_date_balance.csv"), row.names = FALSE)

specs <- list(
  primary = list(), ratio_1_2 = list(ratio = 2), ratio_1_1 = list(ratio = 1), cutpoint_50 = list(cutpoint = -50),
  ici_only = list(keep = d$regimen == "ICI"), ici_antiangiogenic_only = list(keep = d$regimen == "ICI_AAT"),
  from_2019 = list(keep = d$year >= 2019), start_within_180_days = list(keep = d$day <= 180))
sens <- NULL
for (m in names(CUTPOINTS)) for (s in names(specs)) {
  a <- specs[[s]]
  z <- if (is.null(a$keep)) d else d[a$keep, ]
  r <- analyse_marker(z, m, "change", covs, ratio = if (is.null(a$ratio)) 4 else a$ratio, cutpoint = a$cutpoint)
  sens <- rbind(sens, data.frame(marker = m, specification = s, t(r$row)))
}
write.csv(sens, file.path(OUT, "decision_date_sensitivity.csv"), row.names = FALSE)

print(results[, c("state", "marker", "treated", "treated_deaths", "above_hr", "below_hr", "interaction_per_sd_hr",
                  "interaction_per_sd_p", "interaction_q")], digits = 3, row.names = FALSE)
