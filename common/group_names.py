# -*- coding: utf-8 -*-
"""八个治疗组「读者可见命名」的单一真相源（作者 2026-08-14 裁决）。

内部 CSV 令牌 / `main_group` 取值一律不动 —— 这里的 key 就是那些令牌，
只有 value（渲染进图的英文名）会被绘图脚本使用。

GROUP_FULL  —— 全称形式，用于正文、图注、表格、图内空间充裕处。
GROUP_SHORT —— 简写形式（ICI→I, antiangiogenic→T），用于图内空间紧张处
                （森林图行标签、swimmer 面板标题、KM 图例等）。

体例（A1 裁决）：`HAIC concurrent ICI` / `HAIC deferred ICI`，无连字符；
`concurrent`/`deferred` 一律小写、位置在 `HAIC` 之后、治疗名之前。

同一张图内不得混用全称与简写 —— 每个消费脚本在文件头注明选了哪种、为什么。

group_names.R 必须与本文件逐字一致，由 scripts/checks/check_naming_parity.py 守住。
"""

GROUP_FULL = {
    "HAIC_alone":            "HAIC alone",
    "HAIC+I_concurrent":     "HAIC concurrent ICI",
    "HAIC_then_I":           "HAIC deferred ICI",
    "HAIC+T_concurrent":     "HAIC concurrent antiangiogenic",
    "HAIC_then_T":           "HAIC deferred antiangiogenic",
    "HAIC+I+T_concurrent":   "HAIC concurrent ICI + antiangiogenic",
    "HAIC_then_I+T":         "HAIC deferred ICI + antiangiogenic",
    "Systemic_I+T":          "Systemic ICI + antiangiogenic",
}

GROUP_SHORT = {
    "HAIC_alone":            "HAIC alone",
    "HAIC+I_concurrent":     "HAIC concurrent I",
    "HAIC_then_I":           "HAIC deferred I",
    "HAIC+T_concurrent":     "HAIC concurrent T",
    "HAIC_then_T":           "HAIC deferred T",
    "HAIC+I+T_concurrent":   "HAIC concurrent I+T",
    "HAIC_then_I+T":         "HAIC deferred I+T",
    "Systemic_I+T":          "Systemic I+T",
}

# 禁用词清单，供 check_naming_scripts.py 扫描绘图脚本用。字面值只是标记，
# 具体的词边界/上下文判定规则写在断言脚本里（例如 "then" 只挡独立单词，
# 不挡 `HAIC_then_I` 这类内部令牌；"Target" 只挡独立单词，不挡 swimmer 里
# 无关的治疗类别词 "Targeted"）。
FORBIDDEN = ["then", "Immuno", "(conc.)", "(conc)", "Target"]
