# -*- coding: utf-8 -*-
"""Figure 7 — Target trial emulation（CCW + IPCW）。

三行（三个队列）× 2 列（KM | 主森林）。业主 2026-08-01 裁决：敏感性分析森林图
不放进 Figure 7，留作补充材料。小标题已改为「谁 vs 谁」形式。

业主 2026-08-08 裁决：第三行由 cohort_adaptiveI_vs_triplet（延迟 ICI vs 同期
ICI+抗血管）换成 cohort_deferredI_vs_deferredIT（两臂均为生物标志物导向，只差
触发时加不加抗血管药）。被换下的队列仍保留在正文与补充材料中，只是不进主图。
"""
import os
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
from figure_utils import TTE, hstack, stack_images

B = os.path.join(TTE, "output", "step3_tte", "IT_RULES_R_cohorts")
# 行序与正文的 Cohort 命名对齐：panel A=Cohort A、B=Cohort B、C=Cohort D。
# （旧版 panel A 装的是 Cohort B，与正文错位，2026-08-08 一并修正。）
COHORTS = [("A", "cohort_7group_psm02"), ("B", "cohort_3matched"),
           ("C", "cohort_deferredI_vs_deferredIT")]

if __name__ == "__main__":
    print("Figure 7 — TTE")
    rows = [hstack([os.path.join(B, c, "R_Fig1_KM_full.png"),
                    os.path.join(B, c, "R_Fig2_forest.png")]) for _, c in COHORTS]
    stack_images(rows, [l for l, _ in COHORTS], "Figure7")
