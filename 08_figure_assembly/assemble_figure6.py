# -*- coding: utf-8 -*-
"""Figure 6 — RCS × treatment 交互矩阵。

原版 5253x3002（长宽比 1.75）。本流水线的 Fig_Main_RCS_5indicators.png 为 10500x6000，
长宽比同为 1.75 —— 即原版 Figure 6 就是这一个文件，无需拼版，只需选定时间尺度并落盘。

时间尺度：total_os（与 TTE 切点推导所用一致）。landmark 版留作补充材料。
"""
import os, shutil
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
from figure_utils import TTE, OUT_DIR, need, save
from PIL import Image

SRC = os.path.join(TTE, "output", "step1_rcs_interaction", "afp_pivka_composite",
                   "publication_figures", "total_os", "Fig_Main_RCS_5indicators.png")

if __name__ == "__main__":
    print("Figure 6 — RCS 交互矩阵（total_os）")
    save(Image.open(need(SRC)).convert("RGB"), "Figure6")
