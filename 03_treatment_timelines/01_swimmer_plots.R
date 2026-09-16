#!/usr/bin/env Rscript
# Swimmer plot v3 — 8 treatment types, 60-month axis with break, NPG colors
# Each of 7 groups exported as separate PDF/PNG

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(tibble)
})
if (!requireNamespace("patchwork", quietly = TRUE))
  install.packages("patchwork", repos = "https://cloud.r-project.org")
library(patchwork)

.SCRIPT_DIR <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(gsub("~\\+~", " ", f[1]))) else getwd()
})
.COMMON_DIR <- normalizePath(file.path(.SCRIPT_DIR, "..", "common"))
source(file.path(.COMMON_DIR, "paths.R"))  # workspace layout (see common/paths.R)
BASE_DIR <- WORKSPACE   # data/, results/, figures/ live under the workspace
DATA_DIR <- file.path(BASE_DIR, "data")
FIG_DIR  <- file.path(BASE_DIR, "figures", "swimmer_7groups")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# 正文图配色单一真相源 + 八组命名单一真相源
source(file.path(.COMMON_DIR, "palette.R"))
source(file.path(.COMMON_DIR, "group_names.R"))

MAX_PER_GROUP <- 50L
RNG_SEED <- 42L
X_DISPLAY_MAX <- 36  # hard cap for display

GROUP_ORDER <- c(
  "HAIC_alone", "HAIC+I_concurrent", "HAIC_then_I", "HAIC+T_concurrent",
  "HAIC_then_T", "HAIC+I+T_concurrent", "HAIC_then_I+T"
)
# 面板标题渲染进出版图，取自命名真相源的简写形式（GROUP_SHORT）。
GROUP_PRETTY <- GROUP_SHORT[GROUP_ORDER]

# ── 8 treatment types — event 三主色 + 局部根治手段合并单色靠形状区分 ──
TX_LEVELS <- c("HAIC", "Immunotherapy", "Targeted", "TACE", "HAIC+TACE",
               "Resection", "Ablation", "Transplant")
TX_COLORS <- c(
  "HAIC"          = SWIMMER_COLORS[["haic"]],
  "Immunotherapy" = SWIMMER_COLORS[["ici"]],
  "Targeted"      = SWIMMER_COLORS[["antiangiogenic"]],
  "TACE"          = SWIMMER_COLORS[["local_therapy"]],
  "HAIC+TACE"     = SWIMMER_COLORS[["local_therapy"]],
  "Resection"     = SWIMMER_COLORS[["local_therapy"]],
  "Ablation"      = SWIMMER_COLORS[["local_therapy"]],
  "Transplant"    = SWIMMER_COLORS[["local_therapy"]]
)
TX_SHAPES <- c(
  "HAIC"          = 15L,
  "Immunotherapy" = 16L,
  "Targeted"      = 17L,
  "TACE"          = 18L,
  "HAIC+TACE"     = 13L,
  "Resection"     = 8L,
  "Ablation"      = 10L,
  "Transplant"    = 12L
)

# Survival bar: single neutral tone AND single alpha — alive/dead differ only by endpoint symbol
LANE_ALIVE <- SWIMMER_COLORS[["survival_bar"]]
LANE_DEAD  <- SWIMMER_COLORS[["survival_bar"]]
LANE_ALPHA <- 0.85

safe_fname <- function(x) gsub("^_|_$", "", gsub("[^A-Za-z0-9]+", "_", x))

# ── Read data ────────────────────────────────────────────────────
bl <- read_csv(
  file.path(DATA_DIR, "analysis_ready.csv"),
  col_types = cols(.default = col_character()),
  show_col_types = FALSE
) %>%
  type_convert(col_types = cols()) %>%
  filter(main_group %in% GROUP_ORDER) %>%
  mutate(
    first_haic_date = as.Date(first_haic_date),
    death_status = case_when(
      death_status %in% c("Yes", "1") ~ 1L,
      death_status %in% c("No", "0")  ~ 0L,
      TRUE ~ NA_integer_
    ),
    os_months     = as.numeric(os_months),
    haic_episodes = suppressWarnings(as.integer(haic_episodes))
  ) %>%
  filter(!is.na(first_haic_date), !is.na(os_months), os_months >= 0)

events_raw <- read_csv(
  file.path(DATA_DIR, "00_swimmer_plot_events.csv"),
  col_types = cols(.default = col_character()),
  show_col_types = FALSE
) %>% type_convert(col_types = cols())

# ── Right legend (annotate) ──────────────────────────────────────
# 三个非局部事件（HAIC/免疫/抗血管）各占一行；TACE/HAIC+TACE/Resection/
# Ablation/Transplant 五种局部根治手段共用 local_therapy 单色，靠形状区分，
# 合并列在同一 "Local/curative therapy" 小节下。
build_legend_right <- function() {
  y_top <- 0.98
  y_step <- 0.038
  sz_pt <- 3.2
  sz_tx <- 3.2
  sz_hdr <- 3.5

  core_levels <- c("HAIC", "Immunotherapy", "Targeted")
  core_labels <- c("HAIC", "Immunotherapy", "Antiangiogenic therapy")
  local_levels <- c("TACE", "HAIC+TACE", "Resection", "Ablation", "Transplant")
  local_labels <- c("TACE", "HAIC + TACE", "Resection", "Ablation", "Transplant")

  n_rows <- length(core_levels) + 1L + length(local_levels)
  tx_y <- y_top - seq_len(n_rows) * y_step

  # 图例自成一列（不再是压在坐标区上的 inset）：x 轴留到 1.45 才放得下
  # "Local/curative therapy (shape denotes modality)" 这类长行。
  p <- ggplot() + xlim(0, 1.45) + ylim(0.15, 1)

  p <- p + annotate("text", x = 0.03, y = y_top, label = "Treatment event",
                    hjust = 0, size = sz_hdr, fontface = "bold")
  for (i in seq_along(core_levels)) {
    p <- p +
      annotate("point", x = 0.06, y = tx_y[i],
               shape = TX_SHAPES[core_levels[i]], size = sz_pt,
               color = TX_COLORS[core_levels[i]]) +
      annotate("text", x = 0.11, y = tx_y[i],
               label = core_labels[i], hjust = 0, size = sz_tx)
  }

  y_local_hdr <- tx_y[length(core_levels) + 1]
  p <- p + annotate("text", x = 0.03, y = y_local_hdr,
                    label = "Local/curative therapy\n(shape denotes modality)",
                    hjust = 0, size = sz_tx, fontface = "italic")
  for (j in seq_along(local_levels)) {
    row_y <- tx_y[length(core_levels) + 1 + j]
    p <- p +
      annotate("point", x = 0.06, y = row_y,
               shape = TX_SHAPES[local_levels[j]], size = sz_pt,
               color = SWIMMER_COLORS[["local_therapy"]]) +
      annotate("text", x = 0.11, y = row_y,
               label = local_labels[j], hjust = 0, size = sz_tx)
  }

  y_surv_hdr <- tx_y[n_rows] - y_step * 1.2
  p <- p +
    annotate("text", x = 0.03, y = y_surv_hdr, label = "Survival duration",
             hjust = 0, size = sz_hdr, fontface = "bold") +
    annotate("segment", x = 0.06, xend = 0.18, y = y_surv_hdr - y_step,
             yend = y_surv_hdr - y_step,
             color = LANE_ALIVE, linewidth = 2.2, alpha = LANE_ALPHA) +
    annotate("text", x = 0.20, y = y_surv_hdr - y_step,
             label = "Time on study\n(endpoint symbol denotes status)",
             hjust = 0, size = sz_tx)

  y_ep_hdr <- y_surv_hdr - 2.2 * y_step
  p <- p +
    annotate("text", x = 0.03, y = y_ep_hdr, label = "Endpoint",
             hjust = 0, size = sz_hdr, fontface = "bold") +
    annotate("point", x = 0.06, y = y_ep_hdr - y_step,
             shape = 18, size = 3.8, color = "black") +
    annotate("text", x = 0.11, y = y_ep_hdr - y_step,
             label = "Death", hjust = 0, size = sz_tx) +
    annotate("segment", x = 0.06, xend = 0.12,
             y = y_ep_hdr - 2 * y_step, yend = y_ep_hdr - 2 * y_step,
             arrow = arrow(length = unit(0.15, "cm")),
             color = "black", linewidth = 0.6) +
    annotate("text", x = 0.14, y = y_ep_hdr - 2 * y_step,
             label = "Ongoing (alive)", hjust = 0, size = sz_tx)

  y_brk_hdr <- y_ep_hdr - 3.0 * y_step
  p <- p +
    annotate("text", x = 0.03, y = y_brk_hdr, label = "Axis break",
             hjust = 0, size = sz_hdr, fontface = "bold") +
    annotate("text", x = 0.06, y = y_brk_hdr - y_step,
             label = "//  Truncated at 36 mo", hjust = 0, size = 3.0,
             color = "grey40")

  # 不再 coord_fixed：作为独立一列时固定纵横比会把行距压叠。
  p + theme_void() +
    theme(plot.background = element_rect(fill = "transparent", color = NA))
}

build_legend_bottom <- function() {
  # 七列左侧注释统一为深(High)/浅(Low)/NA 三值对，色值共用 SWIMMER_COLORS；
  # 每列列头下方注明该列"高"的实际判据（阈值对齐各列的原始定义）。
  sz <- 3.2
  sub_sz <- 2.6
  pt <- 4.2
  y_key <- 0.92
  y_hdr <- 0.66
  y_sub <- 0.48

  COL_X <- c(0.000, 0.190, 0.370, 0.500, 0.610, 0.720, 0.860)
  col_x <- function(i) COL_X[i]

  col_labels <- c("Distant metastasis", "Max tumor diameter", "Child-Pugh",
                   "PVTT", "AFP", "PIVKA-II", "HAIC courses")
  col_face <- c("bold", "bold", "bold", "bold.italic", "bold.italic", "bold.italic", "bold")
  # 除 PVTT 外，其余六列仅注明 High 判据（Low = 非 High，NA 见共用色块）；
  # PVTT 的 Low 合并了 Absent 与 Vp1/2 两个原始类别，拆成两行写全，避免误读为"仅指 Vp1/2"。
  col_note <- c(
    "High: Yes", "High: >10 cm", "High: B (vs. A)",
    NA,  # PVTT — 两行文案单独处理，见下方循环
    "High: >400 ng/mL", "High: >8000 mAU/mL", "High: 3+ courses"
  )

  p <- ggplot() + xlim(0, 1) + ylim(0.28, 1)

  # 共用的 High / Low / NA 色块
  p <- p +
    annotate("point", x = 0.02, y = y_key, shape = 22, size = pt,
             fill = SWIMMER_COLORS[["anno_high"]], color = "black") +
    annotate("text", x = 0.045, y = y_key, label = "High", hjust = 0, size = sz) +
    annotate("point", x = 0.13, y = y_key, shape = 22, size = pt,
             fill = SWIMMER_COLORS[["anno_low"]], color = "black") +
    annotate("text", x = 0.155, y = y_key, label = "Low", hjust = 0, size = sz) +
    annotate("point", x = 0.22, y = y_key, shape = 22, size = pt,
             fill = SWIMMER_COLORS[["anno_na"]], color = "black") +
    annotate("text", x = 0.245, y = y_key, label = "NA", hjust = 0, size = sz)

  for (i in seq_along(col_labels)) {
    p <- p +
      annotate("text", x = col_x(i), y = y_hdr, label = col_labels[i],
               hjust = 0, size = sz, fontface = col_face[i])
    if (i == 4) {
      # PVTT: Low 合并了 Absent + Vp1/2，写成两行避免只写 "High: Vp3/4" 让人误以为
      # Low 单指 Vp1/2。
      p <- p +
        annotate("text", x = col_x(i), y = y_sub, label = "High: Vp3/4",
                 hjust = 0, size = sub_sz, color = "gray30") +
        annotate("text", x = col_x(i), y = y_sub - 0.15, label = "Low: absent/Vp1-2",
                 hjust = 0, size = sub_sz, color = "gray30")
    } else {
      p <- p +
        annotate("text", x = col_x(i), y = y_sub, label = col_note[i],
                 hjust = 0, size = sub_sz, color = "gray30")
    }
  }

  p + theme_void() +
    coord_fixed(ratio = 0.22) +
    theme(plot.background = element_rect(fill = "white", color = NA))
}

# ── Panel title + group color band ────────────────────────────────
# 八组主色（GROUP_COLORS）在本图唯一的出场处：按 group_key 精确查表，
# 不按循环下标取值，避免面板与颜色张冠李戴。
build_title_band <- function(pretty_lab, n_take, n_total, rng_seed, group_key) {
  band_color <- GROUP_COLORS[[group_key]]
  ggplot() + xlim(0, 1) + ylim(0, 1) +
    annotate("text", x = 0.5, y = 0.80,
             label = sprintf("Swimmer plot: %s", pretty_lab),
             hjust = 0.5, size = 4.2, fontface = "bold") +
    annotate("text", x = 0.5, y = 0.42,
             label = sprintf("Showing %d of %d patients (seed %d)", n_take, n_total, rng_seed),
             hjust = 0.5, size = 2.9, color = "gray40") +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 0.10,
             fill = band_color, color = NA) +
    theme_void() +
    theme(plot.margin = margin(2, 4, 0, 4))
}

# ── Zigzag break helper ──────────────────────────────────────────
# Draws a small "//" zigzag at the end of truncated lanes
make_zigzag_df <- function(indices, x_start, amp = 0.25, n_teeth = 3) {
  if (length(indices) == 0) return(tibble(x = numeric(), y = numeric(), grp = integer()))
  tooth_w <- 1.0 / n_teeth
  purrr::map_dfr(indices, function(idx) {
    xs <- numeric()
    ys <- numeric()
    for (k in seq_len(n_teeth)) {
      xs <- c(xs,
              x_start + (k - 1) * tooth_w,
              x_start + (k - 0.5) * tooth_w,
              x_start + k * tooth_w)
      ys <- c(ys,
              idx - amp,
              idx + amp,
              idx - amp)
    }
    tibble(x = xs, y = ys, grp = idx)
  })
}

# ── Build one group ──────────────────────────────────────────────
build_one_group <- function(group_key, bl, events_raw, max_n, rng_seed) {
  pool <- bl %>% filter(main_group == group_key)
  n_take <- min(as.integer(max_n), nrow(pool))
  if (n_take == 0L) return(invisible(NULL))

  set.seed(rng_seed + which(GROUP_ORDER == group_key))
  sampled <- pool %>%
    slice_sample(n = n_take, replace = FALSE) %>%
    arrange(desc(os_months), patient_id) %>%
    mutate(
      index = row_number(),
      haic_line_cat = case_when(
        haic_episodes <= 1L ~ 1L,
        haic_episodes == 2L ~ 2L,
        TRUE ~ 3L
      ),
      truncated = os_months > X_DISPLAY_MAX,
      os_display = pmin(os_months, X_DISPLAY_MAX),
      lane_color = if_else(death_status == 1L, LANE_DEAD, LANE_ALIVE),
      lane_alpha = LANE_ALPHA
    )

  # 1:1 mapping of treatment_category → event_type (no merging)
  ev <- events_raw %>%
    semi_join(sampled %>% distinct(patient_id), by = "patient_id") %>%
    left_join(sampled %>% select(patient_id, first_haic_date, os_months, os_display, index),
              by = "patient_id") %>%
    mutate(
      start_date = as.Date(start_date),
      time_m = as.numeric(start_date - first_haic_date, units = "days") / 30.44,
      event_type = case_when(
        treatment_category == "HAIC"              ~ "HAIC",
        treatment_category == "Immunotherapy"     ~ "Immunotherapy",
        treatment_category == "Targeted Therapy"  ~ "Targeted",
        treatment_category == "TACE"              ~ "TACE",
        treatment_category == "HAIC+TACE"         ~ "HAIC+TACE",
        treatment_category == "Resection"         ~ "Resection",
        treatment_category == "Ablation"          ~ "Ablation",
        treatment_category == "Liver Transplant"  ~ "Transplant",
        TRUE                                      ~ NA_character_
      ),
      event_type = factor(event_type, levels = TX_LEVELS)
    ) %>%
    filter(!is.na(time_m), !is.na(event_type),
           time_m >= 0, time_m <= X_DISPLAY_MAX)

  # Y-jitter for overlapping events on the same date
  # Group by patient + date, assign vertical offset so stacked types don't hide each other
  ev <- ev %>%
    group_by(patient_id, start_date) %>%
    mutate(
      n_same = n(),
      rank_in_day = row_number(),
      y_jitter = if_else(n_same > 1L,
                         index + (rank_in_day - (n_same + 1) / 2) * 0.18,
                         as.double(index))
    ) %>%
    ungroup()

  # Endpoint markers (clamped to display max)
  death_pts <- sampled %>%
    filter(death_status == 1L) %>%
    transmute(index, time_m = pmin(os_months, X_DISPLAY_MAX))

  alive_pts <- sampled %>%
    filter(death_status != 1L | is.na(death_status)) %>%
    transmute(index, time_m = pmin(os_months, X_DISPLAY_MAX))

  # Zigzag data for truncated lanes
  trunc_idx <- sampled$index[sampled$truncated]
  zz <- make_zigzag_df(trunc_idx, x_start = X_DISPLAY_MAX - 1.0, amp = 0.22, n_teeth = 3)

  # Left-side annotations (7 columns)
  anno <- sampled %>%
    transmute(index, distant_metastasis, tumor_size_category,
              child_pugh_grade, pvtt_classification,
              afp_high, pivka_high, haic_line_cat)

  idx_max <- max(sampled$index)
  pretty_lab <- GROUP_PRETTY[[group_key]]
  n_total <- nrow(pool)

  # ── Main plot ──────────────────────────────────────────────────
  # Draw alive and dead lanes separately to control alpha per group
  alive_lanes <- sampled %>% filter(death_status != 1L | is.na(death_status))
  dead_lanes  <- sampled %>% filter(death_status == 1L)

  p <- ggplot()

  if (nrow(alive_lanes) > 0) {
    p <- p + geom_segment(
      data = alive_lanes,
      aes(x = 0, xend = os_display, y = index, yend = index),
      color = LANE_ALIVE, linewidth = 2.5, alpha = LANE_ALPHA, lineend = "round"
    )
  }
  if (nrow(dead_lanes) > 0) {
    p <- p + geom_segment(
      data = dead_lanes,
      aes(x = 0, xend = os_display, y = index, yend = index),
      color = LANE_DEAD, linewidth = 2.5, alpha = LANE_ALPHA, lineend = "round"
    )
  }

  # Split events: common types first, then rare types (TACE, HAIC+TACE,
  # Resection, Ablation, Transplant) on top with slightly larger size
  rare_types <- c("TACE", "HAIC+TACE", "Resection", "Ablation", "Transplant")
  ev_common <- ev %>% filter(!event_type %in% rare_types)
  ev_rare   <- ev %>% filter(event_type %in% rare_types)

  p <- p +
    geom_point(
      data = ev_common,
      aes(x = time_m, y = y_jitter, color = event_type, shape = event_type),
      size = 2.0, alpha = 0.90, stroke = 0.3
    )
  if (nrow(ev_rare) > 0) {
    p <- p +
      geom_point(
        data = ev_rare,
        aes(x = time_m, y = y_jitter, color = event_type, shape = event_type),
        size = 2.8, alpha = 0.95, stroke = 0.4
      )
  }
  p <- p +
    scale_color_manual(values = TX_COLORS, drop = FALSE, guide = "none") +
    scale_shape_manual(values = TX_SHAPES, drop = FALSE, guide = "none")

  # Death endpoint
  if (nrow(death_pts) > 0) {
    p <- p + geom_point(
      data = death_pts, aes(x = time_m, y = index),
      shape = 18, size = 3, color = "black"
    )
  }
  # Alive endpoint (arrow)
  if (nrow(alive_pts) > 0) {
    p <- p + geom_segment(
      data = alive_pts,
      aes(x = time_m, xend = time_m + 1.2, y = index, yend = index),
      arrow = arrow(length = unit(0.15, "cm")),
      color = "black", linewidth = 0.4
    )
  }

  # Zigzag break marks for truncated lanes
  if (nrow(zz) > 0) {
    p <- p + geom_line(
      data = zz, aes(x = x, y = y, group = grp),
      color = "white", linewidth = 1.8
    ) +
    geom_line(
      data = zz, aes(x = x, y = y, group = grp),
      color = "grey20", linewidth = 0.6
    )
  }

  # ── Left-side 7-column annotation squares (spacing = 1.4) ─────
  # xs[i] 是第 i 列（Distant metastasis ... HAIC courses，与底部图例同序）的
  # x 坐标。以 rev() 让第 1 列落在离时间轴最远（视觉最左）的位置、第 7 列落在
  # 最靠近轴（视觉最右）的位置，使面板左→右顺序与底部图例左→右顺序一致
  # （原先未 rev() 时二者互为镜像：面板左起 Cour...Met，图例左起 Met...Cour）。
  xs <- rev(-seq(1.4, by = 1.4, length.out = 7))  # x positions for 7 columns
  aps <- 3.2  # annotation point size

  p <- p +
    # Col 1: Distant metastasis (High: Yes)
    geom_point(data = subset(anno, distant_metastasis == "Yes"),
               aes(x = xs[1], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_high"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, distant_metastasis == "No"),
               aes(x = xs[1], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_low"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, is.na(distant_metastasis)),
               aes(x = xs[1], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_na"]], color = "black", shape = 22, size = aps) +
    # Col 2: Max tumor diameter (High: >10 cm)
    geom_point(data = subset(anno, tumor_size_category == ">10cm"),
               aes(x = xs[2], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_high"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, tumor_size_category == "≤10cm"),
               aes(x = xs[2], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_low"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, is.na(tumor_size_category)),
               aes(x = xs[2], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_na"]], color = "black", shape = 22, size = aps) +
    # Col 3: Child-Pugh (High: B, worse than A)
    geom_point(data = subset(anno, child_pugh_grade %in% c("B", "C")),
               aes(x = xs[3], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_high"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, child_pugh_grade == "A"),
               aes(x = xs[3], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_low"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, is.na(child_pugh_grade)),
               aes(x = xs[3], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_na"]], color = "black", shape = 22, size = aps) +
    # Col 4: PVTT (High: Vp3/4)
    geom_point(data = subset(anno, pvtt_classification == "Vp3/4"),
               aes(x = xs[4], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_high"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, pvtt_classification %in% c("Absent", "Vp1/2")),
               aes(x = xs[4], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_low"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, is.na(pvtt_classification)),
               aes(x = xs[4], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_na"]], color = "black", shape = 22, size = aps) +
    # Col 5: AFP (High: >400 ng/mL)
    geom_point(data = subset(anno, afp_high == "Yes"),
               aes(x = xs[5], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_high"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, afp_high == "No"),
               aes(x = xs[5], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_low"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, is.na(afp_high)),
               aes(x = xs[5], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_na"]], color = "black", shape = 22, size = aps) +
    # Col 6: PIVKA-II (High: >8000 mAU/mL)
    geom_point(data = subset(anno, pivka_high == "Yes"),
               aes(x = xs[6], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_high"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, pivka_high == "No"),
               aes(x = xs[6], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_low"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, is.na(pivka_high)),
               aes(x = xs[6], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_na"]], color = "black", shape = 22, size = aps) +
    # Col 7: HAIC courses (High: 3+ courses)
    geom_point(data = subset(anno, haic_line_cat >= 3),
               aes(x = xs[7], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_high"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, haic_line_cat %in% c(1, 2)),
               aes(x = xs[7], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_low"]], color = "black", shape = 22, size = aps) +
    geom_point(data = subset(anno, is.na(haic_line_cat)),
               aes(x = xs[7], y = index), inherit.aes = FALSE,
               fill = SWIMMER_COLORS[["anno_na"]], color = "black", shape = 22, size = aps)

  # 面板内七列短列头（竖排，避免 1.4 单位窄列内横排文字互相压字）；
  # 全称/阈值见底部图例。缩写对齐底部图例的完整列名首字母/惯用简写。
  col_short_labels <- c("Met", "Size", "C-P", "PVTT", "AFP", "PIVKA", "Cour")
  hdr_y <- idx_max + 1.0
  for (i in seq_along(xs)) {
    p <- p + annotate("text", x = xs[i], y = hdr_y, label = col_short_labels[i],
                       angle = 90, hjust = 0, vjust = 0.5, size = 2.3, fontface = "bold")
  }

  # Manual axes
  p <- p +
    geom_segment(data = tibble(x = 0, xend = 0, y = 0, yend = idx_max + 0.4),
                 aes(x = x, xend = xend, y = y, yend = yend),
                 color = "black", linewidth = 0.5) +
    geom_segment(data = tibble(x = 0, xend = X_DISPLAY_MAX, y = 0, yend = 0),
                 aes(x = x, xend = xend, y = y, yend = yend),
                 color = "black", linewidth = 0.5) +
    scale_x_continuous(breaks = seq(0, X_DISPLAY_MAX, 12)) +
    coord_cartesian(xlim = c(-10.5, X_DISPLAY_MAX + 1.5), clip = "off") +
    scale_y_continuous(expand = expansion(mult = c(0, 0), add = c(0, 3.2))) +
    xlab("Time from first HAIC (months)") +
    ylab("") +
    theme_classic(base_size = 10, base_family = "Helvetica") +
    theme(
      axis.text.y         = element_blank(),
      axis.line            = element_blank(),
      axis.ticks.x         = element_line(linewidth = 0.5, color = "black"),
      axis.ticks.length.x  = unit(0.15, "cm"),
      axis.ticks.y         = element_blank(),
      legend.position      = "none",
      axis.title.x         = element_text(size = 11, color = "black"),
      axis.text.x          = element_text(size = 9, color = "black"),
      plot.margin          = margin(2, 8, 4, 8)
    )

  # 图例原先是透明底的 inset，压在坐标区内 left=0.58（约第 17 个月）之后，
  # 患者条带与 Ongoing 箭头直接从它身上穿过（"Axis break" 被箭头横穿、
  # "Truncated at 36 mo" 的 T 上盖着 death 菱形）。加不透明白底会挡住真实数据，
  # 因此改为把图例移出坐标区、在右侧单独占一列——彻底不可能重叠。
  p <- (p | build_legend_right()) + plot_layout(widths = c(1, 0.42))

  # 面板标题 + 组色带：八组主色（GROUP_COLORS）在本图唯一的出场处，按 group_key
  # 精确查表（不按循环下标），避免面板与颜色张冠李戴。
  title_band <- build_title_band(pretty_lab, n_take, n_total, rng_seed, group_key)
  top_part <- title_band / p + plot_layout(heights = c(0.6, 8.4))

  # 四张图拼成 Figure 5 时只保留一条底部图例（业主 2026-08-01 裁决）：
  # 置 SWIM_NO_BOTTOM_LEGEND=1 则单图不画底栏，图例由下方单独导出一份。
  if (nzchar(Sys.getenv("SWIM_NO_BOTTOM_LEGEND"))) return(top_part)
  title_band / p / build_legend_bottom() + plot_layout(heights = c(0.6, 6.9, 1.5))
}

# ── Export all groups ────────────────────────────────────────────
saved <- character(0)
for (gk in GROUP_ORDER) {
  comb <- build_one_group(gk, bl, events_raw, MAX_PER_GROUP, RNG_SEED)
  if (is.null(comb)) next
  fn <- safe_fname(gk)
  out_pdf <- file.path(FIG_DIR, paste0("swimmer_", fn, ".pdf"))
  out_png <- file.path(FIG_DIR, paste0("swimmer_", fn, ".png"))
  ggsave(out_pdf, comb, width = 9, height = 8)
  ggsave(out_png, comb, width = 9, height = 8, dpi = 300)
  saved <- c(saved, out_pdf)
}

# 单独导出一份底部图例，供拼版脚本在四张图之下附一次
ggsave(file.path(FIG_DIR, "swimmer_legend_bottom.pdf"), build_legend_bottom(),
       width = 9, height = 1.6)
ggsave(file.path(FIG_DIR, "swimmer_legend_bottom.png"), build_legend_bottom(),
       width = 9, height = 1.6, dpi = 300)

message("Saved ", length(saved), " figures under: ", FIG_DIR)
if (length(saved)) writeLines(basename(saved))
