# 八个治疗组「读者可见命名」的单一真相源 —— 必须与 group_names.py 逐字一致。
# 由 scripts/checks/check_naming_parity.py 守住。

GROUP_FULL <- c(
  "HAIC_alone"          = "HAIC alone",
  "HAIC+I_concurrent"   = "HAIC concurrent ICI",
  "HAIC_then_I"         = "HAIC deferred ICI",
  "HAIC+T_concurrent"   = "HAIC concurrent antiangiogenic",
  "HAIC_then_T"         = "HAIC deferred antiangiogenic",
  "HAIC+I+T_concurrent" = "HAIC concurrent ICI + antiangiogenic",
  "HAIC_then_I+T"       = "HAIC deferred ICI + antiangiogenic",
  "Systemic_I+T"        = "Systemic ICI + antiangiogenic"
)

GROUP_SHORT <- c(
  "HAIC_alone"          = "HAIC alone",
  "HAIC+I_concurrent"   = "HAIC concurrent I",
  "HAIC_then_I"         = "HAIC deferred I",
  "HAIC+T_concurrent"   = "HAIC concurrent T",
  "HAIC_then_T"         = "HAIC deferred T",
  "HAIC+I+T_concurrent" = "HAIC concurrent I+T",
  "HAIC_then_I+T"       = "HAIC deferred I+T",
  "Systemic_I+T"        = "Systemic I+T"
)

FORBIDDEN <- c("then", "Immuno", "(conc.)", "(conc)", "Target")
