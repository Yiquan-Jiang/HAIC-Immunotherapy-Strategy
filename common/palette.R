# 正文图配色的单一真相源 —— 必须与 palette.py 逐字一致。
# 由 scripts/checks/check_palette_parity.py 守住。

GROUP_COLORS <- c(
  "HAIC_alone"          = "#6E7B8B",
  "HAIC+I_concurrent"   = "#C1743C",
  "HAIC+T_concurrent"   = "#D9A45B",
  "HAIC+I+T_concurrent" = "#9E4B33",
  "HAIC_then_I"         = "#2E5E7E",
  "HAIC_then_I+T"       = "#4A7FA5",
  "HAIC_then_T"         = "#7FA8C0",
  "Systemic_I+T"        = "#4E4A5E"
)

ARM_COLORS <- c(
  "deferred"   = "#2E5E7E",
  "concurrent" = "#9E4B33"
)

SWIMMER_COLORS <- c(
  "haic"           = "#5A6470",
  "ici"            = "#2E5E7E",
  "antiangiogenic" = "#C1743C",
  "local_therapy"  = "#7A6E86",
  "survival_bar"   = "#D5D9DD",
  "anno_high"      = "#2E5E7E",
  "anno_low"       = "#C5D5DF",
  "anno_na"        = "#DCDCDC"
)

PATH_COLORS <- c(
  "HAIC"                    = "#5A6470",
  "TACE-HAIC"               = "#1E3446",
  "HAIC-TACE"               = "#9FBBD0",
  "HAIC-RESECTION"          = "#4A2E5C",
  "HAIC-ABLATION"           = "#7A6E86",
  "HAIC-RESECTION-ABLATION" = "#C3ADD2",
  "Other"                   = "#BFBFBF",
  "cat_haic_only"           = "#5A6470",
  "cat_local_curative"      = "#7A6E86",
  "cat_tace"                = "#1E3446",
  "cat_other"               = "#BFBFBF"
)
