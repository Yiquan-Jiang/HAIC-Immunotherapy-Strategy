# -*- coding: utf-8 -*-
"""Figure 4 — 高危亚组的同期 vs 延迟（overlap weighting）。

原版 5323x5118（长宽比 1.04），两行：上 = HAIC+ICI 同期 vs HAIC→ICI，
下 = 加抗血管的同一对比；每行左 = 森林图、右 = 亚组 KM 曲线。

**亚组集合已更换**（远处转移 / 肿瘤数>3 / ALBI 2-3 / composite），与原版的
PVTT / >10cm / 肝外转移不同 —— **图例必须重写，不可照抄原版措辞**。
另注：本节四个亚组的交互检验全部不显著（P .37–.96），图注不得写成
treatment-effect modification。
"""
import os
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
from figure_utils import UG7, hstack, stack_images

SG = os.path.join(UG7, "figures", "subgroup")

def row(arm):
    d = os.path.join(SG, arm)
    return hstack([os.path.join(d, f"ow_subgroup_forest_plot_{arm}.png"),
                   os.path.join(d, f"ow_subgroup_km_curves_{arm}.png")])

if __name__ == "__main__":
    print("Figure 4 — 亚组 OW（新亚组集合）")
    stack_images([row("I"), row("IT")], ["A", "B"], "Figure4")
