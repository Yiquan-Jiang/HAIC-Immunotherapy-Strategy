# -*- coding: utf-8 -*-
"""Figure 5 — swimmer plot（四个关键组）。

原版 2655x8063（长宽比 0.33）。四面板顺序为作者 A4 裁决（2026-08-14）：
  A. HAIC concurrent I
  B. HAIC deferred I
  C. HAIC concurrent I+T
  D. HAIC deferred I+T
"""
import os
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
from figure_utils import UG7, vstack

SW = os.path.join(UG7, "figures", "swimmer_7groups")
GROUPS = ["swimmer_HAIC_I_concurrent.png", "swimmer_HAIC_then_I.png",
          "swimmer_HAIC_I_T_concurrent.png", "swimmer_HAIC_then_I_T.png"]

LEGEND = "swimmer_legend_bottom.png"

if __name__ == "__main__":
    print("Figure 5 — swimmer（四组 + 单条底部图例）")
    # 四张面板由 01_swimmer_plots.R 在 SWIM_NO_BOTTOM_LEGEND=1 下生成（不含底栏），
    # 底部图例单独导出一份，在此附于四张图之下。
    paths = [os.path.join(SW, g) for g in GROUPS] + [os.path.join(SW, LEGEND)]
    vstack(paths, "Figure5", row_letters=True, n_lettered=4)
