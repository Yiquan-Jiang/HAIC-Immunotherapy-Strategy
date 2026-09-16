# -*- coding: utf-8 -*-
"""正文图配色的单一真相源（作者 2026-08-12 裁决：冷暖双极语义色）。

颜色只编码一件事 —— 治疗时机：
  deferred / biomarker-guided 族 = 冷色（蓝）
  concurrent / early 族         = 暖色（赭）
  HAIC alone                    = 中性灰
  Systemic（无 HAIC）           = 深梅灰

蓝/橙轴是色盲最安全的对比轴；族内靠明度梯度区分成员。
改这里等于改全部正文图 —— 绘图脚本不得再写字面色值。
palette.R 必须与本文件逐字一致，由 check_palette_parity.py 守住。
"""

GROUP_COLORS = {
    "HAIC_alone":          "#6E7B8B",   # 石板灰
    "HAIC+I_concurrent":   "#C1743C",   # 黄赭
    "HAIC+T_concurrent":   "#D9A45B",   # 浅赭
    "HAIC+I+T_concurrent": "#9E4B33",   # 砖红
    "HAIC_then_I":         "#2E5E7E",   # 深青蓝
    "HAIC_then_I+T":       "#4A7FA5",   # 中蓝
    "HAIC_then_T":         "#7FA8C0",   # 浅蓝
    "Systemic_I+T":        "#4E4A5E",   # 深梅灰
}

# 双臂图（Fig 4 亚组 OW、Fig 7 TTE）。二者此前红蓝含义相反，此处统一。
ARM_COLORS = {
    "deferred":   "#2E5E7E",
    "concurrent": "#9E4B33",
}

# swimmer 编码的是药物类别与事件类型，不是治疗策略 —— 不套八组色，
# 只归入同一视觉音域（作者 2026-08-12 裁决）。
SWIMMER_COLORS = {
    "haic":           "#5A6470",   # 中性深灰
    "ici":            "#2E5E7E",   # 深青蓝
    "antiangiogenic": "#C1743C",   # 黄赭
    "local_therapy":  "#7A6E86",   # TACE/切除/消融/移植共用，靠形状区分
    "survival_bar":   "#D5D9DD",   # 生存条，死亡/存活靠末端符号区分
    "anno_high":      "#2E5E7E",   # 左侧注释：Yes / 高危 / 高值
    "anno_low":       "#C5D5DF",   # 左侧注释：No / 低危 / 低值
    "anno_na":        "#DCDCDC",   # 左侧注释：NA
}

# 被本方案取代的旧 Okabe-Ito 色值，供扫描断言使用。
LEGACY_COLORS = ["#0072B2", "#E69F00", "#009E73", "#F0E442",
                 "#CC79A7", "#D55E00", "#56B4E9", "#117733"]

# 后续治疗路径（补充材料 Section 8：折叠路径 7 条、合并分类 4 条）。
# 编码的是 HAIC 之后走了哪条术式路径，不是治疗策略时机 —— 按 swimmer 同一裁决，
# 不套八组色，只在中性音域里分两族、族内靠明度分档：
#   灰蓝族（#5A6470 = SWIMMER haic）  未转化为根治的路径（HAIC / TACE）
#   紫灰族（#7A6E86 = SWIMMER local_therapy）  转化为根治性局部治疗的路径
# 2026-08-21：7 条曲线原先挤在两族近似的中性色里（深色 #38414A/#504658、浅色
# #93A0AC/#ABA2B4 几乎同明度同彩度），读者分不出组别。两族的锚色不动，只把
# 深/浅两档各自推到音域两端并拉开色相（灰蓝更冷、紫灰更紫），族内成员再由
# 绘图脚本用线型（实线/虚线/点线）二次编码 —— 仍不越中性音域这条裁决。
PATH_COLORS = {
    "HAIC":                    "#5A6470",   # 灰蓝锚：仅 HAIC
    "TACE-HAIC":               "#1E3446",   # 灰蓝深
    "HAIC-TACE":               "#9FBBD0",   # 灰蓝浅
    "HAIC-RESECTION":          "#4A2E5C",   # 紫灰深
    "HAIC-ABLATION":           "#7A6E86",   # 紫灰锚
    "HAIC-RESECTION-ABLATION": "#C3ADD2",   # 紫灰浅
    "Other":                   "#BFBFBF",   # 其他路径
    "cat_haic_only":           "#5A6470",   # 合并分类：仅 HAIC
    "cat_local_curative":      "#7A6E86",   # 合并分类：HAIC + 根治性局部治疗
    "cat_tace":                "#1E3446",   # 合并分类：HAIC → TACE
    "cat_other":               "#BFBFBF",
}
