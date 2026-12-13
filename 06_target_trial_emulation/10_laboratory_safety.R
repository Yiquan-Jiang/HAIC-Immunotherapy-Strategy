#!/usr/bin/env Rscript
# 10_laboratory_safety.R — laboratory safety inside the target trial emulations (Cohorts A, B and D)
#
# Uses the clones, follow-up and weights of 01_tte_engine.R (day-0 weight x monthly censoring weight). Cohort C exports
# the same tables itself (03_tte_cohort_c_first_ici.R) and is appended to the combined files here.
#
#   primary      any grade >=3 laboratory abnormality within 90 days
#   secondary    the same within 180 days
#   exploratory  single items; death by day 90 / 180; grade >=3 per blood-draw day; HAIC delivery by day 90;
#                share of clones who had started ICI / antiangiogenic therapy
#
# Grade >=3 (CTCAE v5.0): ALT or AST > 5 x ULN, bilirubin > 3 x ULN (x baseline when baseline exceeds the ULN),
# creatinine > 3 x ULN or > 3 x baseline, platelets < 50, neutrophils < 1.0 (10^9/L), haemoglobin < 80 g/L. Patients
# already at grade >=3 at baseline (last value in the 30 days before the first HAIC) are excluded from that item.
# Cumulative incidence: weighted Aalen-Johansen, death as competing event. CIs: patient-level bootstrap in which the
# day-0 and monthly weights are re-estimated and truncated as in the engine. No multiplicity adjustment.
#
# Inputs : output/step3_tte/IT_RULES_R_cohorts/<cohort>/{R_person_period.csv, tv_pp_full.rds};
#          data/tidy_data/HAIC_NO_TACE_4_TIDY_baseline.csv; data/labs_long.csv (patient_sn, lab_date, item, value);
#          data/treatments_long.csv (patient_id, start_date, has_haic)
# Outputs: output/step3_tte/laboratory_safety/
# Environment: TOX_N_BOOT (default 500); TOX_SUF = TTE_OUT_SUFFIX of the engine run to read
suppressPackageStartupMessages(library(dplyr))

args_all <- commandArgs(trailingOnly = FALSE)
fa <- args_all[grepl("^--file=", args_all)]
SCRIPT_DIR <- if (length(fa)) dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/")) else getwd()
.COMMON_DIR <- normalizePath(file.path(SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))

SUF  <- Sys.getenv("TOX_SUF", "")
RUNS <- file.path(OUTPUT_DIR, "step3_tte", "IT_RULES_R_cohorts")
OUT  <- file.path(OUTPUT_DIR, "step3_tte", paste0("laboratory_safety", SUF))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
COH <- c(A = "cohort_7group_psm02", B = "cohort_3matched", D = "cohort_adaptiveI_vs_triplet")
N_BOOT <- as.integer(Sys.getenv("TOX_N_BOOT", "500"))
ARMS <- c("dynamic", "early_combo")
GRID <- 0:180                                            # days of the cumulative-incidence curve
mo <- function(days) round(days / 30.44, 6)

# ---- engine output ------------------------------------------------------------------------------
load_run <- function(cohort) {
  d <- readRDS(file.path(RUNS, paste0(cohort, SUF), "tv_pp_full.rds"))
  # constants the engine's weight functions look up
  assign("TV_PROB_FLOOR", d$prob_floor, envir = globalenv()); assign("DAY0_WEIGHTS", d$day0, envir = globalenv())
  pp <- read.csv(file.path(RUNS, paste0(cohort, SUF), "R_person_period.csv"), stringsAsFactors = FALSE)
  pp$patient_id <- as.character(pp$patient_id)
  pp$start <- round(pp$start, 6); pp$stop <- round(pp$stop, 6); pp$row <- seq_len(nrow(pp))
  d$pp <- pp
  d$n_dyn <- nrow(d$dyn_pp)
  d$pool <- d$pool_dyn$patient_id
  stopifnot(identical(pp$patient_id, as.character(c(d$dyn_pp$patient_id, d$early_pp$patient_id))),
            identical(pp$arm, rep(ARMS, c(d$n_dyn, nrow(d$early_pp)))), identical(d$pool, d$pool_early$patient_id))
  d$idx_dyn   <- split(seq_len(d$n_dyn), as.character(d$dyn_pp$patient_id))
  d$idx_early <- split(seq_len(nrow(d$early_pp)), as.character(d$early_pp$patient_id))
  w <- weights_for(d, seq_along(d$pool))                 # full sample: must reproduce the engine's weights
  stopifnot(max(abs(w - pp$sw)) < 1e-9)
  d
}

# Weight per person-period row in the sample `bi` (indices into the pool). A patient drawn m times gets m x the weight,
# which equals duplicating the rows; patients not drawn get 0.
weights_for <- function(d, bi) {
  ids <- d$pool[bi]
  one_arm <- function(pp, idx, pool, pooled) {
    rows <- unlist(idx[ids], use.names = FALSE)
    x <- pp[rows, , drop = FALSE]
    w <- if (pooled) d$fit_pooled(x, d$ipcw_vars) else d$fit_fixed(x, d$ipcw_vars)
    w <- w * d$fit_day0(pool[bi, ], d$ipcw_vars)[match(x$patient_id, ids)]
    w <- pmin(w, quantile(w, d$truncation))
    s <- rowsum(w, rows)
    out <- numeric(nrow(pp)); out[as.integer(rownames(s))] <- s[, 1]
    out
  }
  c(one_arm(d$dyn_pp, d$idx_dyn, d$pool_dyn, TRUE), one_arm(d$early_pp, d$idx_early, d$pool_early, d$early_pooled))
}
runs <- lapply(COH, load_run)
cat("Weights re-estimated here equal the engine's weights in every cohort.\n")

# ---- laboratory values and HAIC dates -----------------------------------------------------------
ids <- sort(unique(unlist(lapply(runs, function(r) r$pp$patient_id))))
bl <- read.csv(file.path(TIDY_DIR, "HAIC_NO_TACE_4_TIDY_baseline.csv"), stringsAsFactors = FALSE)
bl$patient_id <- as.character(bl$patient_id)
bl <- bl[bl$patient_id %in% ids, c("patient_id", "sex", "first_haic_date", "days_haic_to_immune", "days_haic_to_target")]
stopifnot(nrow(bl) == length(ids), all(bl$sex %in% c("Male", "Female")))
t0 <- setNames(as.Date(bl$first_haic_date), bl$patient_id)

ITEMS <- c("alt", "ast", "tbil", "creatinine", "plt", "neut", "hb")
labs <- read.csv(file.path(DATA_DIR, "labs_long.csv"), stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
labs$patient_id <- as.character(labs$patient_sn)
labs <- labs[labs$patient_id %in% bl$patient_id & labs$item %in% ITEMS, ]
labs$day <- as.integer(as.Date(labs$lab_date) - t0[labs$patient_id])
labs <- labs[order(labs$patient_id, labs$item, labs$lab_date), ]

male <- setNames(bl$sex == "Male", bl$patient_id)
ULN <- list(alt = function(p) ifelse(male[p], 59, 41), ast = function(p) rep(34, length(p)),
            tbil = function(p) rep(20.5, length(p)), creatinine = function(p) ifelse(male[p], 104, 84))
draws <- NULL                                            # one row per laboratory value, days 1-180
first_abnormal <- function(it) {
  b <- labs[labs$item == it & labs$day >= -30 & labs$day <= 0, ]
  b <- b[!duplicated(b$patient_id, fromLast = TRUE), ]
  b0 <- setNames(setNames(b$value, b$patient_id)[bl$patient_id], bl$patient_id)
  post <- labs[labs$item == it & labs$day >= 1 & labs$day <= 180, ]
  p <- post$patient_id; v <- post$value; base <- b0[p]
  hit <- switch(it,
    alt = , ast = { u <- ULN[[it]](p); v > ifelse(!is.na(base) & base > u, 5 * base, 5 * u) },
    tbil = { u <- ULN$tbil(p); v > ifelse(!is.na(base) & base > u, 3 * base, 3 * u) },
    creatinine = (v > 3 * ULN$creatinine(p)) | (!is.na(base) & v > 3 * base),
    plt = v < 50, neut = v < 1.0, hb = v < 80)
  hit[is.na(hit)] <- FALSE
  applicable <- switch(it, plt = is.na(b0) | b0 >= 50, neut = is.na(b0) | b0 >= 1.0, hb = is.na(b0) | b0 >= 80,
                       rep(TRUE, length(b0)))
  names(applicable) <- bl$patient_id
  draws <<- rbind(draws, data.frame(patient_id = p, day = post$day, hit = hit & applicable[p]))
  first <- tapply(post$day[hit], p[hit], min)
  data.frame(patient_id = bl$patient_id, item = it, applicable = applicable, tox_day = as.numeric(first[bl$patient_id]))
}
tox <- do.call(rbind, lapply(ITEMS, first_abnormal))
any_item <- tox %>% group_by(patient_id) %>%
  summarise(item = "any", applicable = TRUE, tox_day = suppressWarnings(min(tox_day[applicable], na.rm = TRUE)), .groups = "drop") %>%
  mutate(tox_day = ifelse(is.finite(tox_day), tox_day, NA))
tox <- rbind(tox, as.data.frame(any_item))
draw_days <- draws %>% filter(day <= 90) %>% group_by(patient_id, day) %>% summarise(hit = any(hit), .groups = "drop")

tr <- read.csv(file.path(DATA_DIR, "treatments_long.csv"), stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
tr$patient_id <- as.character(tr$patient_id)
tr <- tr[tr$patient_id %in% bl$patient_id & tr$has_haic == 1, c("patient_id", "start_date")]
tr$day <- as.integer(as.Date(tr$start_date) - t0[tr$patient_id])
tr <- unique(tr[order(tr$patient_id, tr$day), c("patient_id", "day")])
first4 <- function(day) { d <- day[day <= 120]; d[seq_len(min(4, length(d)))] }
delivery <- tr %>% group_by(patient_id) %>%
  summarise(cycles_90 = sum(day <= 90), delayed = any(diff(first4(day)) > 35), n_int = length(first4(day)) - 1, .groups = "drop")

# ---- estimators (W = weight per person-period row) ----------------------------------------------
# weighted Aalen-Johansen cumulative incidence of event 1 at the months in `at` (events 1 and 2 compete)
cif <- function(start, stop, etype, w, at) {
  ev <- sort(unique(stop[etype > 0]))
  if (!length(ev)) return(rep(0, length(at)))
  cs <- c(0, cumsum(w[order(start)])); ce <- c(0, cumsum(w[order(stop)]))
  n_risk <- cs[findInterval(ev, sort(start), left.open = TRUE) + 1] - ce[findInterval(ev, sort(stop), left.open = TRUE) + 1]
  total <- function(sel) { r <- rowsum(w[sel], match(stop[sel], ev)); v <- numeric(length(ev)); v[as.integer(rownames(r))] <- r[, 1]; v }
  h1 <- total(etype == 1) / n_risk
  h  <- h1 + (if (any(etype == 2)) total(etype == 2) else 0) / n_risk
  F1 <- cumsum(c(1, head(cumprod(1 - h), -1)) * h1)
  k <- findInterval(at + 1e-9, ev)
  ifelse(k == 0, 0, F1[pmax(k, 1)])
}
cif_arms <- function(d, W, at) sapply(ARMS, function(a) {
  w <- W[d$row]; s <- d$arm == a & w > 0
  cif(d$start[s], d$stop[s], d$etype[s], w[s], at) })

# person-period rows cut at the first abnormality: etype 1 = abnormality, 2 = death without one
competing <- function(pp, td, tau) {
  d <- pp[td$applicable[match(pp$patient_id, td$patient_id)], ]
  t_tox <- mo(td$tox_day[match(d$patient_id, td$patient_id)])
  end <- pmin(ifelse(is.na(t_tox), Inf, t_tox), tau)
  ok <- d$start < end; d <- d[ok, ]; t_tox <- t_tox[ok]; end <- end[ok]
  d$etype <- ifelse(!is.na(t_tox) & t_tox > d$start & t_tox <= d$stop & t_tox <= tau, 1L,
                    ifelse(d$event_k == 1 & d$stop <= end, 2L, 0L))
  d$stop <- pmin(d$stop, end)
  d[d$stop > d$start, ]
}
at_day <- function(pp, day) pp[pp$start < mo(day) & pp$stop >= mo(day), ]

prepare <- function(pp) {
  P <- list(e1 = list(), death = transform(pp, etype = event_k))
  for (it in c("any", ITEMS)) for (wd in c(90, 180))
    P$e1[[paste(it, wd, sep = "|")]] <- competing(pp, tox[tox$item == it, ], mo(wd))
  x <- merge(draw_days, pp[, c("patient_id", "arm", "start", "stop", "row")], by = "patient_id")
  P$draws <- x[mo(x$day) > x$start & mo(x$day) <= x$stop, ]
  a <- at_day(pp, 90)
  P$delivery <- cbind(a, delivery[match(a$patient_id, delivery$patient_id), c("cycles_90", "delayed", "n_int")])
  P
}
estimate <- function(P, W) {
  out <- c()
  put <- function(key, v) out[paste(key, c("dyn", "early", "diff"), sep = "|")] <<- c(v[1], v[2], v[1] - v[2])
  arm_mean <- function(x, y, ok = TRUE) { w <- W[x$row]
    sapply(ARMS, function(a) { s <- x$arm == a & w > 0 & ok; sum(x[[y]][s] * w[s]) / sum(w[s]) }) }
  for (key in names(P$e1)) put(paste0("grade3|", key), cif_arms(P$e1[[key]], W, mo(as.numeric(sub(".*\\|", "", key)))))
  for (wd in c(90, 180)) put(paste0("death|", wd), cif_arms(P$death, W, mo(wd)))
  put("grade3_per_draw_day", arm_mean(P$draws, "hit"))
  put("haic_cycles", arm_mean(P$delivery, "cycles_90"))
  put("haic_delayed", arm_mean(P$delivery, "delayed", P$delivery$n_int > 0))
  cv <- cif_arms(P$e1[["any|180"]], W, mo(GRID))
  c(out, setNames(as.vector(cv), paste("curve", rep(ARMS, each = length(GRID)), GRID, sep = "|")))
}

# ---- run ----------------------------------------------------------------------------------------
long <- NULL; prepared <- list()
for (i in seq_along(COH)) {
  k <- names(COH)[i]; d <- runs[[k]]
  P <- prepared[[k]] <- prepare(d$pp)
  est <- estimate(P, d$pp$sw)
  set.seed(20261207 + i)
  bt <- sapply(seq_len(N_BOOT), function(b)
    estimate(P, weights_for(d, sample(length(d$pool), length(d$pool), replace = TRUE)))[names(est)])
  q <- apply(bt, 1, quantile, c(0.025, 0.975), na.rm = TRUE)
  long <- rbind(long, data.frame(cohort = k, key = names(est), est = unname(est), lo = q[1, ], hi = q[2, ],
                                 n_boot_ok = rowSums(!is.na(bt)), row.names = NULL))
  cat(sprintf("Cohort %s: %d replicates\n", k, N_BOOT))
}

# ---- tables -------------------------------------------------------------------------------------
pair <- function(k, stem) {
  g <- function(x) long[long$cohort == k & long$key == paste(stem, x, sep = "|"), ]
  r <- g("diff"); c(g("dyn")$est, g("early")$est, r$est, r$lo, r$hi, r$n_boot_ok)
}
per_cohort <- function(f) do.call(rbind, lapply(names(COH), f))
with_c <- function(x, f) {                               # append Cohort C
  p <- file.path(OUTPUT_DIR, "step3_tte", "cohortC_ici_t0", "safety", f)
  if (file.exists(p)) x <- bind_rows(x, read.csv(p, stringsAsFactors = FALSE))
  write.csv(x, file.path(OUT, f), row.names = FALSE)
  invisible(x)
}
e1 <- with_c(per_cohort(function(k) do.call(rbind, lapply(names(prepared[[k]]$e1), function(key) {
  v <- pair(k, paste0("grade3|", key)); d <- prepared[[k]]$e1[[key]]
  data.frame(cohort = k, item = sub("\\|.*", "", key), window_d = as.numeric(sub(".*\\|", "", key)),
             cif_dynamic = v[1], cif_early = v[2], diff = v[3], lo = v[4], hi = v[5],
             events_dynamic = sum(d$etype == 1 & d$arm == "dynamic"), events_early = sum(d$etype == 1 & d$arm == "early_combo"),
             n_boot_ok = v[6]) }))), "E1_grade3_lab_cif.csv")
e4 <- with_c(per_cohort(function(k) do.call(rbind, lapply(c(90, 180), function(wd) { v <- pair(k, paste0("death|", wd))
  data.frame(cohort = k, day = wd, death_dynamic = v[1], death_early = v[2], diff = v[3], lo = v[4], hi = v[5], n_boot_ok = v[6]) }))),
  "E4_early_death.csv")
with_c(per_cohort(function(k) { v <- pair(k, "grade3_per_draw_day"); x <- prepared[[k]]$draws
  data.frame(cohort = k, draws_dynamic = sum(x$arm == "dynamic"), draws_early = sum(x$arm == "early_combo"),
             rate_dynamic = v[1], rate_early = v[2], diff = v[3], lo = v[4], hi = v[5], n_boot_ok = v[6]) }),
  "E5_grade3_per_draw_day.csv")
write.csv(per_cohort(function(k) { cy <- pair(k, "haic_cycles"); de <- pair(k, "haic_delayed"); x <- prepared[[k]]$delivery
  data.frame(cohort = k, clones_dynamic = sum(x$arm == "dynamic"), clones_early = sum(x$arm == "early_combo"),
             cycles_dynamic = cy[1], cycles_early = cy[2], cycles_diff = cy[3], cycles_lo = cy[4], cycles_hi = cy[5],
             delayed_dynamic = de[1], delayed_early = de[2], delayed_diff = de[3], delayed_lo = de[4], delayed_hi = de[5]) }),
  file.path(OUT, "E6_haic_delivery.csv"), row.names = FALSE)

# descriptive, point estimates only
n_days <- table(draw_days$patient_id)
by_arm <- function(k, day, f) do.call(rbind, lapply(ARMS, function(a) {
  x <- at_day(runs[[k]]$pp, day); x <- x[x$arm == a, ]; data.frame(arm = a, f(x)) }))
with_c(per_cohort(function(k) cbind(cohort = k, by_arm(k, 90, function(x) {
  n <- as.numeric(n_days[x$patient_id]); n[is.na(n)] <- 0
  data.frame(clones_at_day90 = nrow(x), weighted_mean_draw_days = sum(n * x$sw) / sum(x$sw)) }))), "draw_days_1_90_by_arm.csv")
started <- function(x, col, day) { s <- setNames(bl[[col]], bl$patient_id)[x$patient_id]; sum(x$sw * (!is.na(s) & s <= day)) / sum(x$sw) }
write.csv(per_cohort(function(k) do.call(rbind, lapply(c(91, 183, 365), function(day) cbind(cohort = k, day = day,
  by_arm(k, day, function(x) data.frame(clones = nrow(x), ici_started = started(x, "days_haic_to_immune", day),
                                        antiangiogenic_started = started(x, "days_haic_to_target", day))))))),
  file.path(OUT, "E7_systemic_exposure.csv"), row.names = FALSE)

with_c(per_cohort(function(k) { x <- long[long$cohort == k & grepl("^curve", long$key), ]
  data.frame(cohort = k, arm = rep(ARMS, each = length(GRID)), day = GRID, cif = x$est, lo = x$lo, hi = x$hi) }), "cif_curves.csv")
with_c(per_cohort(function(k) do.call(rbind, lapply(ARMS, function(a) { x <- prepared[[k]]$e1[["any|180"]]; x <- x[x$arm == a, ]
  at <- seq(0, 180, 30)
  data.frame(cohort = k, arm = a, day = at, n = sapply(at, function(t) length(unique(
    if (t == 0) x$patient_id else x$patient_id[x$start < mo(t) & x$stop >= mo(t)])))) }))), "cif_n_at_risk.csv")
write.csv(long[!grepl("^curve", long$key), ], file.path(OUT, "all_estimates_long.csv"), row.names = FALSE)

pct <- function(x) round(100 * x, 1)
cat("\nAny grade >=3 laboratory abnormality, % (guided, comparator, difference, 95% CI)\n")
print(e1 %>% filter(item == "any") %>% transmute(cohort, window_d, pct(cif_dynamic), pct(cif_early), pct(diff), pct(lo), pct(hi)))
cat("\nDeath, %\n")
print(e4 %>% transmute(cohort, day, pct(death_dynamic), pct(death_early), pct(diff), pct(lo), pct(hi)))
