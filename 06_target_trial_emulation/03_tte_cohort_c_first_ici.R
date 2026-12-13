#!/usr/bin/env Rscript
# =============================================================================
# 03_tte_cohort_c_first_ici.R — Cohort C: target trial with time zero = first ICI dose after induction HAIC
#
# Question: once ICI is started after induction HAIC, should an antiangiogenic agent be started with it,
# or can it be deferred?
#
# Eligibility (everything known at T0 = first ICI dose):
#   first-line HAIC (no systemic therapy before first HAIC); first HAIC on/after 2019-01-01, as in 01_tte_engine.R;
#   first ICI > 14 days after first HAIC (i.e. not the concurrent strategy); no antiangiogenic before ICI start;
#   antiangiogenic start date recorded when given; follow-up beyond ICI start.
# Strategies (grace G = 30 days, = CONC_WINDOW_DAYS of the main engine):
#   "ICI + antiangiogenic"            antiangiogenic started within G days of ICI
#   "ICI, antiangiogenic deferred"    no antiangiogenic within G days (a later start is allowed)
# Clone-censor-weight. Censoring weights from covariates measured at T0: baseline tumour burden, labs in the
#   30 days before ICI (AFP, PIVKA, ALBI, platelets, NLR), HAIC history (cycles, days from first HAIC), ICI year.
#   Deferred arm: pooled logistic over {day 0, days 1..G}; immediate arm: logistic at day G among those alive.
#   Stabilised (marginal numerators), truncated at the 99th percentile per arm.
# Outcome: OS from T0 (os_days of the analysis dataset, i.e. the 3-year-from-HAIC truncation of the main analysis).
# Secondary: grade >=3 lab abnormality (CTCAE, definitions of 10_laboratory_safety.R, baseline = last
#   value in the 30 days before ICI) by 90 / 180 days with death as competing risk; death by 90 / 180 days.
# HR / risk differences: deferred minus immediate (HR < 1 favours deferring the antiangiogenic agent).
#
# Inputs (workspace): data/tidy_data/HAIC_NO_TACE_4_TIDY_baseline.csv, data/labs_long.csv, data/treatments_long.csv,
#   optional data/tte_exclude_ids.csv (ineligible patients, column patient_id)
# Outputs: output/step3_tte/cohortC_ici_t0/ (results, qc/, safety/) and, in the engine's file format for the figure
#   scripts, output/step3_tte/IT_RULES_R_cohorts/cohort_C_ici_t0/
# Environment: TTE_N_BOOT (default 500)
# =============================================================================
suppressPackageStartupMessages({ library(survival); library(dplyr) })
set.seed(20261209)
args_all <- commandArgs(trailingOnly = FALSE)
fa <- args_all[grepl("^--file=", args_all)]
SCRIPT_DIR <- if (length(fa)) dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/")) else getwd()
.COMMON_DIR <- normalizePath(file.path(SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))
OUT  <- file.path(OUTPUT_DIR, "step3_tte", "cohortC_ici_t0")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
N_BOOT <- as.integer(Sys.getenv("TTE_N_BOOT", "500")); TAUS_M <- c(6, 12, 24); G_MAIN <- 30; TRUNC <- 0.99; MD <- 30.44

# ── eligibility ──────────────────────────────────────────────────────────────
bl <- read.csv(file.path(TIDY_DIR, "HAIC_NO_TACE_4_TIDY_baseline.csv"), stringsAsFactors = FALSE)
bl$patient_id <- as.character(bl$patient_id)
flow <- data.frame(step = character(0), n = integer(0))
step <- function(lab, d) { flow[nrow(flow) + 1, ] <<- list(lab, nrow(d)); cat(sprintf("%-62s %5d\n", lab, nrow(d))); d }
d <- step("Analysis dataset", bl)
d <- step("No systemic therapy before first HAIC", d[d$main_group != "before_haic", ])
d <- step("First HAIC on or after 2019-01-01", d[as.Date(d$first_haic_date) >= as.Date("2019-01-01"), ])
excl_file <- file.path(DATA_DIR, "tte_exclude_ids.csv")
if (file.exists(excl_file)) {
  ex_ids <- as.character(read.csv(excl_file, stringsAsFactors = FALSE)$patient_id)
  d <- step("Not on the list of ineligible patients", d[!(d$patient_id %in% ex_ids), ])
}
d <- step("ICI started > 14 days after first HAIC",
          d[d$has_immunotherapy == "Yes" & !is.na(d$days_haic_to_immune) & d$days_haic_to_immune > 14, ])
d <- step("Antiangiogenic start date recorded when given",
          d[!(d$has_target_therapy == "Yes" & is.na(d$days_haic_to_target)), ])
d$tI <- d$days_haic_to_immune
d$s  <- ifelse(d$has_target_therapy == "Yes", d$days_haic_to_target - d$tI, NA)  # antiangiogenic start, days from T0
d <- step("No antiangiogenic before ICI start", d[is.na(d$s) | d$s >= 0, ])
d$fu <- d$os_days - d$tI
d <- step("Follow-up beyond ICI start (eligible)", d[d$fu > 0, ])
d$event <- as.integer(d$death_status == "Yes")
write.csv(flow, file.path(OUT, "flow.csv"), row.names = FALSE)

# ── covariates at T0 ─────────────────────────────────────────────────────────
labs <- read.csv(file.path(DATA_DIR, "labs_long.csv"), stringsAsFactors = FALSE,
                 fileEncoding = "UTF-8-BOM")
labs$patient_id <- as.character(labs$patient_sn)
labs <- labs[labs$patient_id %in% d$patient_id & !is.na(labs$value), c("patient_id", "lab_date", "item", "value")]
ici_date <- setNames(as.Date(d$first_immune_date), d$patient_id)
labs$day <- as.integer(as.Date(labs$lab_date) - ici_date[labs$patient_id])
labs <- labs[order(labs$patient_id, labs$item, labs$lab_date), ]
last_pre <- function(it) {
  x <- labs[labs$item == it & labs$day >= -30 & labs$day <= 0, ]
  x <- x[!duplicated(x$patient_id, fromLast = TRUE), ]
  unname(setNames(x$value, x$patient_id)[d$patient_id])
}
for (it in c("afp", "pivka", "alb", "tbil", "plt", "neut", "lymph", "hb", "alt", "ast", "creatinine"))
  d[[paste0(it, "_t0")]] <- last_pre(it)

tr <- read.csv(file.path(DATA_DIR, "treatments_long.csv"), stringsAsFactors = FALSE,
               fileEncoding = "UTF-8-BOM")
tr$patient_id <- as.character(tr$patient_id)
tr <- tr[tr$patient_id %in% d$patient_id & tr$has_haic == 1, ]
tr <- tr[as.Date(tr$start_date) < ici_date[tr$patient_id], ]
cyc <- tapply(as.character(as.Date(tr$start_date)), tr$patient_id, function(x) length(unique(x)))
d$haic_cycles <- as.numeric(cyc[d$patient_id]); d$haic_cycles[is.na(d$haic_cycles)] <- 0

med <- function(x) { x[is.na(x)] <- median(x, na.rm = TRUE); x }
d <- d %>% mutate(
  sex_male   = as.integer(sex == "Male"),
  tumor_size = med(tumor_max_diameter_cm),
  multifocal = as.integer(tumor_count_category != "Solitary"),
  pvtt_vp34  = as.integer(pvtt_classification == "Vp3/4"),
  pvtt_vp12  = as.integer(pvtt_classification == "Vp1/2"),
  metastasis = as.integer(coalesce(distant_metastasis, "No") == "Yes"),
  lymph_node = as.integer(coalesce(lymph_node_metastasis, "No") == "Yes"),
  ascites_y  = as.integer(ascites != "Absent"),
  varices_y  = as.integer(varices == "Yes"),
  # labs at T0
  afp_t0_miss   = as.integer(is.na(afp_t0)),   log_afp_t0   = med(log1p(afp_t0)),
  pivka_t0_miss = as.integer(is.na(pivka_t0)), log_pivka_t0 = med(log1p(pivka_t0)),
  albi_t0    = med(0.66 * log10(tbil_t0) - 0.085 * alb_t0),          # bilirubin umol/L, albumin g/L
  plt_t0_100 = med(plt_t0 / 100),
  log_nlr_t0 = med(log(pmax(neut_t0, 0.01) / pmax(lymph_t0, 0.01))),
  log_tI     = log(tI),
  ici_year   = as.integer(format(ici_date[patient_id], "%Y")),
  yr_2021_22 = as.integer(ici_year %in% 2021:2022),
  yr_2023p   = as.integer(ici_year >= 2023),
  # baseline (first HAIC) versions, for the baseline-only sensitivity model
  log_afp_bl   = med(log1p(afp)), log_pivka_bl = med(log1p(pivka)),
  albi_bl      = med(0.66 * log10(tbil) - 0.085 * alb)
)
COV_T0 <- c("age", "sex_male", "tumor_size", "multifocal", "pvtt_vp12", "pvtt_vp34", "metastasis", "lymph_node",
            "ascites_y", "varices_y", "log_afp_t0", "afp_t0_miss", "log_pivka_t0", "pivka_t0_miss", "albi_t0",
            "plt_t0_100", "log_nlr_t0", "log_tI", "haic_cycles", "yr_2021_22", "yr_2023p")
COV_BL <- c("age", "sex_male", "tumor_size", "multifocal", "pvtt_vp12", "pvtt_vp34", "metastasis", "lymph_node",
            "ascites_y", "varices_y", "log_afp_bl", "log_pivka_bl", "albi_bl", "yr_2021_22", "yr_2023p")
cat(sprintf("T0 lab availability: AFP %.0f%%, PIVKA %.0f%%, albumin %.0f%%, platelets %.0f%%\n",
            100 * mean(!is.na(d$afp_t0)), 100 * mean(!is.na(d$pivka_t0)), 100 * mean(!is.na(d$alb_t0)),
            100 * mean(!is.na(d$plt_t0))))

# ── grade >= 3 lab abnormality after T0 (definitions of 10_laboratory_safety.R; baseline = last value in 30 d pre-ICI)
male <- setNames(d$sex == "Male", d$patient_id)
ULN <- list(alt = function(p) ifelse(male[p], 59, 41), ast = function(p) rep(34, length(p)),
            tbil = function(p) rep(20.5, length(p)), creatinine = function(p) ifelse(male[p], 104, 84))
ITEMS <- c("alt", "ast", "tbil", "creatinine", "plt", "neut", "hb")
draw_hits <- list()
for (it in ITEMS) {
  b0 <- setNames(d[[paste0(it, "_t0")]], d$patient_id)
  post <- labs[labs$item == it & labs$day >= 1 & labs$day <= 180, ]
  p <- post$patient_id; v <- post$value; base <- b0[p]
  hit <- switch(it,
    alt = , ast = { u <- ULN[[it]](p); thr <- ifelse(!is.na(base) & base > u, 5 * base, 5 * u); v > thr },
    tbil = { u <- ULN$tbil(p); thr <- ifelse(!is.na(base) & base > u, 3 * base, 3 * u); v > thr },
    creatinine = { u <- ULN$creatinine(p); (v > 3 * u) | (!is.na(base) & v > 3 * base) },
    plt = v < 50, neut = v < 1.0, hb = v < 80)
  hit[is.na(hit)] <- FALSE
  applicable <- switch(it, plt = is.na(b0) | b0 >= 50, neut = is.na(b0) | b0 >= 1.0,
                       hb = is.na(b0) | b0 >= 80, rep(TRUE, length(b0)))
  names(applicable) <- d$patient_id
  hit <- hit & applicable[p]
  f <- tapply(post$day[hit], p[hit], min)
  d[[paste0("tox_", it)]] <- as.numeric(f[d$patient_id])
  d[[paste0("app_", it)]] <- unname(applicable)
  draw_hits[[it]] <- data.frame(patient_id = p, day = post$day, hit = as.integer(hit))
}
d$tox_day <- suppressWarnings(apply(d[, paste0("tox_", ITEMS)], 1,
                                    function(r) if (all(is.na(r))) NA else min(r, na.rm = TRUE)))
draws <- do.call(rbind, draw_hits); draws <- draws[draws$day <= 90, ]
draws <- aggregate(hit ~ patient_id + day, draws, max)          # one row per blood-draw day, 1-90
d$orig_id <- d$patient_id

# ── censoring weights ────────────────────────────────────────────────────────
fit_weights <- function(dd, covs, G, trunc = TRUNC, weighted = TRUE) {
  n <- nrow(dd)
  if (!weighted) return(list(def1 = rep(1, n), def2 = rep(1, n), imm2 = rep(1, n), raw = NULL))
  X <- dd[, covs, drop = FALSE]
  fx <- paste(covs, collapse = " + ")
  # deferred arm: P(start antiangiogenic on day 0) and P(start in days 1..G | not on day 0)
  y0 <- as.integer(!is.na(dd$s) & dd$s == 0)
  y1 <- as.integer(!is.na(dd$s) & dd$s >= 1 & dd$s <= G & dd$s < dd$fu)
  pl <- rbind(cbind(X, y = y0, int1 = 0L), cbind(X[y0 == 0, , drop = FALSE], y = y1[y0 == 0], int1 = 1L))
  if (sum(pl$y[pl$int1 == 1]) > 0) {
    m  <- suppressWarnings(glm(as.formula(paste("y ~ int1 +", fx)), binomial, data = pl))
    m0 <- glm(y ~ int1, binomial, data = pl)
    h0 <- predict(m, cbind(X, int1 = 0L), type = "response"); h1 <- predict(m, cbind(X, int1 = 1L), type = "response")
    h0m <- predict(m0, data.frame(int1 = 0L), type = "response"); h1m <- predict(m0, data.frame(int1 = 1L), type = "response")
  } else {
    m <- suppressWarnings(glm(as.formula(paste("y ~", fx)), binomial, data = cbind(X, y = y0)))
    h0 <- predict(m, X, type = "response"); h0m <- mean(y0); h1 <- rep(0, n); h1m <- 0
  }
  def1 <- (1 - h0m) / (1 - h0)
  def2 <- def1 * (1 - h1m) / (1 - h1)
  # immediate arm: P(started within G | alive beyond day G)
  at <- dd$fu > G
  yi <- as.integer(!is.na(dd$s) & dd$s <= G)
  mi <- suppressWarnings(glm(as.formula(paste("y ~", fx)), binomial, data = cbind(X, y = yi)[at, ]))
  imm2 <- mean(yi[at]) / predict(mi, X, type = "response")
  # truncation among the clones that carry each weight
  def_ok <- !(!is.na(dd$s) & dd$s <= G & dd$s < dd$fu)
  cap <- function(w, use) pmin(w, quantile(w[use], trunc))
  list(def1 = cap(def1, y0 == 0), def2 = cap(def2, def_ok & at), imm2 = cap(imm2, yi == 1 & at),
       raw = data.frame(h0 = h0, h1 = h1, p_imm = predict(mi, X, type = "response"), def1 = def1, def2 = def2,
                        imm2 = imm2), m_def = m, m_imm = mi)
}

# ── clone-censor long data (time in days; ev 0 = censored, 1/2 = event codes) ──
build_long <- function(dd, W, G, fu, ev) {
  pid <- dd$patient_id
  imm_ok <- !is.na(dd$s) & dd$s <= G
  r1 <- data.frame(pid, arm = "immediate", start = 0, stop = pmin(fu, G), ev = ifelse(fu <= G, ev, 0L), w = 1)
  k2 <- imm_ok & fu > G
  r2 <- data.frame(pid = pid[k2], arm = "immediate", start = G, stop = fu[k2], ev = ev[k2], w = W$imm2[k2])
  dev <- !is.na(dd$s) & dd$s <= G & dd$s < fu
  d1 <- data.frame(pid, arm = "deferred", start = 0, stop = ifelse(dev, dd$s, pmin(fu, G)),
                   ev = ifelse(!dev & fu <= G, ev, 0L), w = W$def1)
  d1 <- d1[d1$stop > 0, ]
  k4 <- !dev & fu > G
  d2 <- data.frame(pid = pid[k4], arm = "deferred", start = G, stop = fu[k4], ev = ev[k4], w = W$def2[k4])
  L <- rbind(r1, r2, d1, d2)
  L$A <- as.integer(L$arm == "deferred")
  L
}

# weighted Aalen-Johansen: returns S (all-cause event-free) and F1 (cumulative incidence of ev == 1) at `at` days
wcurve <- function(L, at) {
  tt <- sort(unique(L$stop[L$ev > 0]))
  S <- 1; F1 <- 0; Ss <- numeric(length(tt)); Fs <- numeric(length(tt))
  for (i in seq_along(tt)) {
    t <- tt[i]; risk <- L$start < t & L$stop >= t
    Y <- sum(L$w[risk]); e <- L$stop == t & risk
    d1 <- sum(L$w[e & L$ev == 1]); dall <- sum(L$w[e & L$ev > 0])
    F1 <- F1 + S * d1 / Y; S <- S * (1 - dall / Y); Ss[i] <- S; Fs[i] <- F1
  }
  idx <- findInterval(at, tt)
  list(S = ifelse(idx == 0, 1, Ss[pmax(idx, 1)]), F1 = ifelse(idx == 0, 0, Fs[pmax(idx, 1)]), tt = tt, Ss = Ss)
}
rmst <- function(cv, tau_d) {
  t <- c(0, cv$tt[cv$tt < tau_d], tau_d); s <- c(1, cv$Ss[cv$tt < tau_d])
  sum(diff(t) * s) / MD
}

safety_long <- function(dd, W, G, it) {
  if (it == "any") { keep <- rep(TRUE, nrow(dd)); td <- dd$tox_day
  } else { keep <- dd[[paste0("app_", it)]]; td <- dd[[paste0("tox_", it)]] }
  dd <- dd[keep, ]; Wk <- lapply(W[c("def1", "def2", "imm2")], function(w) w[keep]); td <- td[keep]
  tox_ev <- !is.na(td) & td <= dd$fu
  build_long(dd, Wk, G, ifelse(tox_ev, td, dd$fu), ifelse(tox_ev, 1L, ifelse(dd$event == 1, 2L, 0L)))
}
e5_rate <- function(L, dd) {
  orig <- setNames(dd$orig_id, dd$patient_id)
  x <- merge(data.frame(orig = unname(orig[L$pid]), arm = L$arm, start = L$start, stop = L$stop, w = L$w),
             draws, by.x = "orig", by.y = "patient_id")
  x <- x[x$day > x$start & x$day <= x$stop, ]
  sapply(c("deferred", "immediate"), function(a) { s <- x$arm == a; sum(x$w[s] * x$hit[s]) / sum(x$w[s]) })
}
GRID_D <- 0:180
analyze <- function(dd, covs = COV_T0, G = G_MAIN, trunc = TRUNC, weighted = TRUE, full = TRUE) {
  W <- fit_weights(dd, covs, G, trunc, weighted)
  L <- build_long(dd, W, G, dd$fu, dd$event)
  cx <- coxph(Surv(start, stop, ev) ~ A, data = L, weights = w, cluster = pid, robust = TRUE)
  out <- c(logHR = unname(coef(cx)), se = sqrt(vcov(cx)[1, 1]))
  if (!full) return(list(est = out, W = W, L = L))
  cd <- wcurve(L[L$A == 1, ], c(90, 180)); ci <- wcurve(L[L$A == 0, ], c(90, 180))
  for (tau in TAUS_M) {
    out[paste0("rmst_def_", tau)] <- rmst(cd, tau * MD); out[paste0("rmst_imm_", tau)] <- rmst(ci, tau * MD)
    out[paste0("rmst_", tau)] <- out[[paste0("rmst_def_", tau)]] - out[[paste0("rmst_imm_", tau)]]
  }
  out["death90_def"] <- 1 - cd$S[1]; out["death90_imm"] <- 1 - ci$S[1]
  out["death180_def"] <- 1 - cd$S[2]; out["death180_imm"] <- 1 - ci$S[2]
  # safety: time to first grade >=3 lab abnormality (1) or death without one (2); any item and each item
  for (it in c("any", ITEMS)) {
    Ls <- safety_long(dd, W, G, it)
    sd_ <- wcurve(Ls[Ls$A == 1, ], c(90, 180)); si <- wcurve(Ls[Ls$A == 0, ], c(90, 180))
    out[paste0("tox_", it, c("_90_def", "_90_imm", "_180_def", "_180_imm"))] <- c(sd_$F1[1], si$F1[1], sd_$F1[2], si$F1[2])
    if (it == "any") {
      out[paste0("cif_def_", GRID_D)] <- wcurve(Ls[Ls$A == 1, ], GRID_D)$F1
      out[paste0("cif_imm_", GRID_D)] <- wcurve(Ls[Ls$A == 0, ], GRID_D)$F1
    }
  }
  out["tox90_def"] <- out[["tox_any_90_def"]]; out["tox90_imm"] <- out[["tox_any_90_imm"]]
  out["tox180_def"] <- out[["tox_any_180_def"]]; out["tox180_imm"] <- out[["tox_any_180_imm"]]
  r5 <- e5_rate(L, dd); out["e5_def"] <- r5[1]; out["e5_imm"] <- r5[2]
  list(est = out, W = W, L = L, cd = cd, ci = ci)
}

# ── main analysis ────────────────────────────────────────────────────────────
main <- analyze(d)
e <- main$est
cat(sprintf("\nPrimary: HR deferred vs immediate %.2f (%.2f-%.2f)\n", exp(e["logHR"]),
            exp(e["logHR"] - 1.96 * e["se"]), exp(e["logHR"] + 1.96 * e["se"])))

boot <- t(sapply(seq_len(N_BOOT), function(b) {
  i <- sample(nrow(d), replace = TRUE); db <- d[i, ]; db$patient_id <- paste0(db$patient_id, "_", seq_along(i))
  r <- tryCatch(analyze(db)$est, error = function(err) NULL)
  if (is.null(r)) rep(NA, length(e)) else r[names(e)]
}))
cat(sprintf("Bootstrap replicates OK: %d / %d\n", sum(complete.cases(boot)), N_BOOT))
bci <- function(x) quantile(x, c(.025, .975), na.rm = TRUE)

# composition
G <- G_MAIN
comp <- data.frame(
  quantity = c("Eligible patients", "Deaths (whole follow-up)",
               "Antiangiogenic on the day of first ICI", "Antiangiogenic days 1-30 after ICI",
               "Antiangiogenic days 31-90", "Antiangiogenic > 90 days", "No antiangiogenic",
               "Median days first HAIC -> first ICI", "Median HAIC cycles before ICI",
               "Median follow-up from ICI, months (reverse KM)"),
  value = c(nrow(d), sum(d$event), sum(d$s == 0, na.rm = TRUE), sum(d$s >= 1 & d$s <= 30, na.rm = TRUE),
            sum(d$s > 30 & d$s <= 90, na.rm = TRUE), sum(d$s > 90, na.rm = TRUE), sum(is.na(d$s)),
            median(d$tI), median(d$haic_cycles),
            round(summary(survfit(Surv(fu, 1 - event) ~ 1, data = d))$table[["median"]] / MD, 1)))
write.csv(comp, file.path(OUT, "composition.csv"), row.names = FALSE)

Lm <- main$L
arm_n <- function(a) {
  x <- Lm[Lm$arm == a, ]
  c(clones = length(unique(x$pid)), deaths = sum(x$ev), adherent_beyond_G = sum(x$start == G),
    ess_beyond_G = { w <- x$w[x$start == G]; sum(w)^2 / sum(w^2) },
    w_p50 = median(x$w[x$start == G]), w_max = max(x$w))
}
an <- rbind(deferred = arm_n("deferred"), immediate = arm_n("immediate"))
write.csv(data.frame(arm = rownames(an), round(an, 2)), file.path(OUT, "arm_summary.csv"), row.names = FALSE)

res <- data.frame(
  estimate = c("HR (deferred vs immediate), robust", sprintf("RMST difference %d m (months)", TAUS_M),
               "Death by 90 d (deferred)", "Death by 90 d (immediate)", "Death by 90 d difference",
               "Death by 180 d difference", "Grade>=3 lab by 90 d (deferred)", "Grade>=3 lab by 90 d (immediate)",
               "Grade>=3 lab by 90 d difference", "Grade>=3 lab by 180 d difference"),
  value = c(exp(e[["logHR"]]), e[paste0("rmst_", TAUS_M)], e[["death90_def"]], e[["death90_imm"]],
            e[["death90_def"]] - e[["death90_imm"]], e[["death180_def"]] - e[["death180_imm"]],
            e[["tox90_def"]], e[["tox90_imm"]], e[["tox90_def"]] - e[["tox90_imm"]],
            e[["tox180_def"]] - e[["tox180_imm"]]))
bcol <- function(x) bci(x)
lo_hi <- rbind(exp(e[["logHR"]] + c(-1.96, 1.96) * e[["se"]]),
               t(sapply(paste0("rmst_", TAUS_M), function(k) bcol(boot[, k]))),
               bcol(boot[, "death90_def"]), bcol(boot[, "death90_imm"]),
               bcol(boot[, "death90_def"] - boot[, "death90_imm"]),
               bcol(boot[, "death180_def"] - boot[, "death180_imm"]),
               bcol(boot[, "tox90_def"]), bcol(boot[, "tox90_imm"]),
               bcol(boot[, "tox90_def"] - boot[, "tox90_imm"]),
               bcol(boot[, "tox180_def"] - boot[, "tox180_imm"]))
res$lo <- lo_hi[, 1]; res$hi <- lo_hi[, 2]
res$boot_HR_lo <- NA; res$boot_HR_hi <- NA
res[1, c("boot_HR_lo", "boot_HR_hi")] <- exp(bci(boot[, "logHR"]))
res$p <- NA; res$p[1] <- 2 * pnorm(-abs(e[["logHR"]] / e[["se"]]))
write.csv(res, file.path(OUT, "main_results.csv"), row.names = FALSE)
print(res, digits = 3)

# ── sensitivity analyses ─────────────────────────────────────────────────────
sens_row <- function(lab, ...) {
  r <- analyze(..., full = FALSE)$est
  data.frame(analysis = lab, HR = exp(r[["logHR"]]), lo = exp(r[["logHR"]] - 1.96 * r[["se"]]),
             hi = exp(r[["logHR"]] + 1.96 * r[["se"]]))
}
d42 <- d[d$tI >= 42, ]
sens <- rbind(
  sens_row("Primary (G = 30 d, T0 covariates, 99th pctl truncation)", d),
  sens_row("Grace 14 d", d, G = 14),
  sens_row("Grace 60 d", d, G = 60),
  sens_row("Truncation 95th pctl", d, trunc = 0.95),
  sens_row("No truncation", d, trunc = 1),
  sens_row("Unweighted", d, weighted = FALSE),
  sens_row("Baseline (first-HAIC) covariates only, no T0 information", d, covs = COV_BL),
  sens_row(sprintf("ICI started >= 42 d after first HAIC (n = %d)", nrow(d42)), d42)
)
write.csv(sens, file.path(OUT, "sensitivity.csv"), row.names = FALSE)
print(sens, digits = 3)

# ── balance among clones still followed beyond the grace period ──────────────
W <- main$W
imm_set <- !is.na(d$s) & d$s <= G & d$fu > G
def_set <- !(!is.na(d$s) & d$s <= G & d$s < d$fu) & d$fu > G
smd <- function(x, w1, w0, s1, s0) {
  m1 <- weighted.mean(x[s1], w1[s1]); m0 <- weighted.mean(x[s0], w0[s0])
  v1 <- sum(w1[s1] * (x[s1] - m1)^2) / sum(w1[s1]); v0 <- sum(w0[s0] * (x[s0] - m0)^2) / sum(w0[s0])
  (m1 - m0) / sqrt((v1 + v0) / 2)
}
one <- rep(1, nrow(d))
bal <- data.frame(covariate = COV_T0,
                  smd_unweighted = sapply(COV_T0, function(v) smd(d[[v]], one, one, def_set, imm_set)),
                  smd_weighted = sapply(COV_T0, function(v) smd(d[[v]], W$def2, W$imm2, def_set, imm_set)))
write.csv(bal, file.path(OUT, "balance_smd.csv"), row.names = FALSE)
cat(sprintf("Max |SMD| beyond grace: unweighted %.2f, weighted %.2f\n",
            max(abs(bal$smd_unweighted)), max(abs(bal$smd_weighted))))

# ── weighted survival curves ─────────────────────────────────────────────────
grid <- seq(0, 36 * MD, by = 7)
curve_df <- data.frame(month = grid / MD,
                       deferred = wcurve(Lm[Lm$A == 1, ], grid)$S,
                       immediate = wcurve(Lm[Lm$A == 0, ], grid)$S)
write.csv(curve_df, file.path(OUT, "km_weighted.csv"), row.names = FALSE)
png(file.path(OUT, "Fig_cohortC_ici_t0_km.png"), width = 1800, height = 1400, res = 250)
par(mar = c(6.5, 4.5, 2, 1))
plot(curve_df$month, curve_df$immediate, type = "s", lwd = 2, col = "#B2182B", ylim = c(0, 1), xlim = c(0, 36),
     xlab = "Months from first ICI dose", ylab = "Overall survival (weighted)", las = 1, xaxt = "n")
axis(1, at = seq(0, 36, 6))
lines(curve_df$month, curve_df$deferred, type = "s", lwd = 2, col = "#2166AC")
legend("topright", bty = "n", lwd = 2, col = c("#B2182B", "#2166AC"),
       legend = c("ICI + antiangiogenic within 30 days", "ICI, antiangiogenic deferred"))
legend("bottomleft", bty = "n", legend = sprintf("HR %.2f (95%% CI %.2f to %.2f)", res$value[1], res$lo[1], res$hi[1]))
at_m <- seq(0, 36, 6)
nr <- function(a) sapply(at_m * MD, function(t) { x <- Lm[Lm$arm == a, ]; length(unique(x$pid[x$start <= t & x$stop > t])) })
mtext("No. at risk", side = 1, line = 3.6, adj = 0, cex = 0.75)
mtext(nr("immediate"), side = 1, line = 4.5, at = at_m, cex = 0.7, col = "#B2182B")
mtext(nr("deferred"), side = 1, line = 5.4, at = at_m, cex = 0.7, col = "#2166AC")
invisible(dev.off())
cat("Done ->", OUT, "\n")

# =============================================================================
# Exports for the figure scripts
#   CX  engine-format files (arm "dynamic" = antiangiogenic deferred, "early_combo" = within 30 days), time in months
#   QC  inputs of 09_tte_quality_figures_cohort_c.py
#   SF  safety estimates in the format of 10_laboratory_safety.R
# =============================================================================
CX <- file.path(OUTPUT_DIR, "step3_tte", "IT_RULES_R_cohorts", "cohort_C_ici_t0"); QC <- file.path(OUT, "qc"); SF <- file.path(OUT, "safety")
for (p in c(CX, QC, SF)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
Lm <- main$L; W <- main$W
arm_eng <- function(A) ifelse(A == 1, "dynamic", "early_combo")
pp <- data.frame(patient_id = Lm$pid, arm = arm_eng(Lm$A), start = Lm$start / MD, stop = Lm$stop / MD,
                 event_k = Lm$ev, sw = Lm$w)
pp$A <- as.integer(pp$arm == "dynamic")
fit_m <- coxph(Surv(start, stop, event_k) ~ A, data = pp, weights = sw, cluster = patient_id, robust = TRUE)
stopifnot(abs(unname(coef(fit_m)) - e[["logHR"]]) < 1e-8)
zph <- cox.zph(fit_m)
write.csv(pp[, c("patient_id", "arm", "start", "stop", "event_k", "sw")], file.path(CX, "R_person_period.csv"),
          row.names = FALSE)
write.csv(data.frame(variable = "A (antiangiogenic deferred vs within 30 days)", chisq = zph$table["A", "chisq"],
                     df = zph$table["A", "df"], p_value = zph$table["A", "p"],
                     interpretation = ifelse(zph$table["A", "p"] < 0.05, "PH assumption violated", "PH assumption holds")),
          file.path(CX, "R_cox_zph_test.csv"), row.names = FALSE)

evalue <- function(h) { if (is.na(h)) return(NA); h <- if (h >= 1) h else 1 / h; h + sqrt(h * (h - 1)) }
hr <- exp(e[["logHR"]]); hr_ci <- exp(e[["logHR"]] + c(-1, 1) * 1.96 * e[["se"]])
ev_ci <- if (hr_ci[1] > 1) evalue(hr_ci[1]) else if (hr_ci[2] < 1) evalue(hr_ci[2]) else 1
km_tab <- function(A) { cv <- wcurve(Lm[Lm$A == A, ], 0); data.frame(time = c(0, cv$tt / MD), surv = c(1, cv$Ss)) }
km_d <- km_tab(1); km_i <- km_tab(0)
wmed <- function(k) { i <- which(k$surv <= 0.5)[1]; if (is.na(i)) NA else k$time[i] }
clone_end <- Lm %>% group_by(pid, arm) %>% arrange(stop, .by_group = TRUE) %>%
  summarise(os_m = max(stop) / MD, event = max(ev), sw = last(w), .groups = "drop")
imm_ok <- !is.na(d$s) & d$s <= G; dev_def <- !is.na(d$s) & d$s <= G & d$s < d$fu
cens_imm <- setNames(!imm_ok & d$fu > G, d$patient_id); cens_def <- setNames(dev_def & d$s > 0, d$patient_id)
clone_end$censored <- as.integer(ifelse(clone_end$arm == "deferred", cens_def[clone_end$pid], cens_imm[clone_end$pid]))
nd <- sum(clone_end$arm == "deferred"); ni <- sum(clone_end$arm == "immediate")
write.csv(data.frame(HR = hr, HR_lo = hr_ci[1], HR_hi = hr_ci[2], HR_p = 2 * pnorm(-abs(e[["logHR"]] / e[["se"]])),
                     E_value = evalue(hr), E_value_CI = ev_ci, n_eligible = nrow(d), n_dyn = nd, n_early = ni,
                     events_dyn = an["deferred", "deaths"], events_early = an["immediate", "deaths"],
                     censored_dyn = sum(clone_end$censored[clone_end$arm == "deferred"]),
                     censored_early = sum(clone_end$censored[clone_end$arm == "immediate"]),
                     median_dyn = wmed(km_d), median_early = wmed(km_i),
                     ess_dyn = an["deferred", "ess_beyond_G"], ess_early = an["immediate", "ess_beyond_G"],
                     ph_test_p = zph$table["A", "p"]),
          file.path(CX, "R_main_results.csv"), row.names = FALSE)
write.csv(km_d, file.path(CX, "km_dynamic.csv"), row.names = FALSE)
write.csv(km_i, file.path(CX, "km_early_combo.csv"), row.names = FALSE)
risk <- do.call(rbind, lapply(c(1, 0), function(A) do.call(rbind, lapply(seq(0, 36, 6), function(t) {
  x <- Lm[Lm$A == A & Lm$start <= t * MD & Lm$stop > t * MD, ]
  data.frame(time = t, n_at_risk = length(unique(x$pid)), arm = arm_eng(A)) }))))
write.csv(risk, file.path(CX, "R_risk_table.csv"), row.names = FALSE)
rm_tab <- do.call(rbind, lapply(TAUS_M, function(tau) {
  b <- boot[, paste0("rmst_", tau)]; est <- e[[paste0("rmst_", tau)]]
  data.frame(tau = tau, rmst_dyn = e[[paste0("rmst_def_", tau)]], rmst_early = e[[paste0("rmst_imm_", tau)]],
             delta = est, ci_lo = bci(b)[1], ci_hi = bci(b)[2], p = 2 * pnorm(-abs(est / sd(b, na.rm = TRUE))),
             boot_mean = mean(b, na.rm = TRUE)) }))
write.csv(rm_tab, file.path(CX, "R_Table3_RMST.csv"), row.names = FALSE)
sens_out <- sens; names(sens_out) <- c("analysis", "HR", "CI_lo", "CI_hi")
sens_out$P <- sapply(seq_len(nrow(sens)), function(i) { z <- log(sens$HR[i]) / ((log(sens$hi[i]) - log(sens$lo[i])) / (2 * 1.96)); 2 * pnorm(-abs(z)) })
sens_out$E_value <- c(evalue(hr), rep(NA, nrow(sens) - 1)); sens_out$E_value_CI <- c(ev_ci, rep(NA, nrow(sens) - 1))
write.csv(sens_out, file.path(CX, "R_Table4_sensitivity.csv"), row.names = FALSE)
write.csv(data.frame(patient_id = clone_end$pid, arm = arm_eng(as.integer(clone_end$arm == "deferred")),
                     os_m = clone_end$os_m, event = clone_end$event, sw = clone_end$sw, sw_ipcw = clone_end$sw,
                     censored = clone_end$censored),
          file.path(CX, "R_clone_dataset.csv"), row.names = FALSE)

# qc/: per-patient weights and censoring-model fits, per-clone adherence, balance, follow-up
write.csv(data.frame(patient_id = d$patient_id, s = d$s, fu_m = d$fu / MD, event = d$event, tI = d$tI,
                     ici_year = d$ici_year, W$raw, def1_trunc = W$def1, def2_trunc = W$def2, imm2_trunc = W$imm2,
                     started_within_G = as.integer(imm_ok), alive_beyond_G = as.integer(d$fu > G)),
          file.path(QC, "patient_weights.csv"), row.names = FALSE)
coef_tab <- function(m, lab) { s <- summary(m)$coefficients
  data.frame(model = lab, term = rownames(s), estimate = s[, 1], se = s[, 2], OR = exp(s[, 1]), p = s[, 4]) }
write.csv(rbind(coef_tab(W$m_def, "Deferred arm: start of antiangiogenic (day 0; days 1-30)"),
                coef_tab(W$m_imm, "Immediate arm: antiangiogenic started by day 30, among patients alive at day 30")),
          file.path(QC, "censoring_model_coefficients.csv"), row.names = FALSE)
adh <- rbind(
  data.frame(patient_id = d$patient_id, arm = "immediate",
             adherence = ifelse(imm_ok, ifelse(d$s == 0, "Adherent: antiangiogenic with first ICI dose",
                                               "Adherent: antiangiogenic within days 1-30"),
                         ifelse(d$fu <= G, "Adherent: died or censored before day 30, no antiangiogenic",
                                "Non-adherent: no antiangiogenic by day 30")),
             censored = as.integer(cens_imm), s = d$s),
  data.frame(patient_id = d$patient_id, arm = "deferred",
             adherence = ifelse(dev_def, ifelse(d$s == 0, "Non-adherent: antiangiogenic with first ICI dose",
                                                "Non-adherent: antiangiogenic within days 1-30"),
                         ifelse(!is.na(d$s), "Adherent: antiangiogenic started after day 30", "Adherent: no antiangiogenic")),
             censored = as.integer(cens_def), s = d$s))
write.csv(adh, file.path(QC, "clone_adherence.csv"), row.names = FALSE)
write.csv(bal, file.path(QC, "balance_smd.csv"), row.names = FALSE)
rk <- survfit(Surv(fu / MD, 1 - event) ~ 1, data = d)
write.csv(data.frame(time = rk$time, surv = rk$surv), file.path(QC, "reverse_km.csv"), row.names = FALSE)
fu_tab <- do.call(rbind, lapply(c("deferred", "immediate"), function(a) {
  x <- clone_end[clone_end$arm == a, ]
  data.frame(arm = a, clones = nrow(x), deaths = sum(x$event), artificially_censored = sum(x$censored),
             administratively_censored = sum(x$event == 0 & x$censored == 0),
             person_months = sum(Lm$stop[Lm$arm == a] - Lm$start[Lm$arm == a]) / MD) }))
write.csv(fu_tab, file.path(QC, "followup_by_arm.csv"), row.names = FALSE)

# safety/: grade >=3 items, early death, rate per draw day, cumulative-incidence curve
pair_ci <- function(k_def, k_imm) { b <- boot[, k_def] - boot[, k_imm]
  c(e[[k_def]], e[[k_imm]], e[[k_def]] - e[[k_imm]], bci(b), sum(!is.na(b))) }
E1 <- do.call(rbind, lapply(c("any", ITEMS), function(it) {
  Ls <- safety_long(d, W, G, it)
  do.call(rbind, lapply(c(90, 180), function(wd) {
    v <- pair_ci(sprintf("tox_%s_%d_def", it, wd), sprintf("tox_%s_%d_imm", it, wd))
    data.frame(cohort = "C", item = it, window_d = wd, cif_dynamic = v[1], cif_early = v[2], diff = v[3],
               lo = v[4], hi = v[5], events_dynamic = sum(Ls$ev == 1 & Ls$stop <= wd & Ls$A == 1),
               events_early = sum(Ls$ev == 1 & Ls$stop <= wd & Ls$A == 0), n_boot_ok = v[6]) })) }))
write.csv(E1, file.path(SF, "E1_grade3_lab_cif.csv"), row.names = FALSE)
E4 <- do.call(rbind, lapply(c(90, 180), function(wd) { v <- pair_ci(sprintf("death%d_def", wd), sprintf("death%d_imm", wd))
  data.frame(cohort = "C", day = wd, death_dynamic = v[1], death_early = v[2], diff = v[3], lo = v[4], hi = v[5],
             n_boot_ok = v[6]) }))
write.csv(E4, file.path(SF, "E4_early_death.csv"), row.names = FALSE)
v <- pair_ci("e5_def", "e5_imm")
x5 <- merge(data.frame(orig = Lm$pid, arm = Lm$arm, start = Lm$start, stop = Lm$stop), draws,
            by.x = "orig", by.y = "patient_id"); x5 <- x5[x5$day > x5$start & x5$day <= x5$stop, ]
write.csv(data.frame(cohort = "C", draws_dynamic = sum(x5$arm == "deferred"), draws_early = sum(x5$arm == "immediate"),
                     rate_dynamic = v[1], rate_early = v[2], diff = v[3], lo = v[4], hi = v[5], n_boot_ok = v[6]),
          file.path(SF, "E5_grade3_per_draw_day.csv"), row.names = FALSE)
nd90 <- table(draws$patient_id)
a90 <- Lm[Lm$start < 90 & Lm$stop >= 90, ]
a90$d <- as.numeric(nd90[a90$pid]); a90$d[is.na(a90$d)] <- 0
write.csv(a90 %>% group_by(arm) %>% summarise(cohort = "C", clones_at_day90 = n(),
                                              weighted_mean_draw_days = sum(d * w) / sum(w), .groups = "drop") %>%
            mutate(arm = arm_eng(as.integer(arm == "deferred"))),
          file.path(SF, "draw_days_1_90_by_arm.csv"), row.names = FALSE)
cur <- do.call(rbind, lapply(c("def", "imm"), function(a) {
  k <- paste0("cif_", a, "_", GRID_D); q <- apply(boot[, k], 2, bci)
  data.frame(cohort = "C", arm = ifelse(a == "def", "dynamic", "early_combo"), day = GRID_D, cif = unname(e[k]),
             lo = q[1, ], hi = q[2, ]) }))
write.csv(cur, file.path(SF, "cif_curves.csv"), row.names = FALSE)
Ls <- safety_long(d, W, G, "any")
nar <- do.call(rbind, lapply(c(1, 0), function(A) do.call(rbind, lapply(seq(0, 180, 30), function(t) {
  x <- Ls[Ls$A == A & Ls$start <= t & Ls$stop > t, ]
  data.frame(cohort = "C", arm = arm_eng(A), day = t, n = length(unique(x$pid))) }))))
write.csv(nar, file.path(SF, "cif_n_at_risk.csv"), row.names = FALSE)
cat("Exports written to", CX, "and", OUT, "\n")
