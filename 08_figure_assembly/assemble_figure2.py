# -*- coding: utf-8 -*-
"""Figure 2 — 八组总生存。

原版 4500x5345，四个面板：
  A  未加权 KM（全部八组）
  B  CBPS-IPTW 加权 KM
  C  HR 森林图 vs HAIC alone（加权前 | overlap 加权后，并排）
  D  RMST 差 vs HAIC alone（τ = 12 / 24 / 36 个月）
"""
import os
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
from figure_utils import UG7, hstack, stack_images
from PIL import Image
from figure_utils import need

KM = os.path.join(UG7, "figures", "km_8group")
OW = os.path.join(UG7, "figures", "ow_vs_haic_alone_8group")

if __name__ == "__main__":
    print("Figure 2 — 八组 OS")
    ab = hstack([os.path.join(KM, "01_km_all_before_psm.png"),
                 os.path.join(KM, "km_7groups_template_matched.png")], letters=["A", "B"])
    c  = Image.open(need(os.path.join(OW, "HR_forest_ow_vs_haic_alone.png"))).convert("RGB")
    d  = Image.open(need(os.path.join(KM, "rmst_forest.png"))).convert("RGB")
    stack_images([ab, c, d], ["", "C", "D"], "Figure2")
