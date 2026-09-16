# -*- coding: utf-8 -*-
"""Figure 3 — PSM 头对头总生存（4 个配对 × PSM 前/后）。

原版 2622x5916（长宽比 0.44），4 行 2 列，每行一个配对、行内左=PSM 前右=PSM 后。
本流水线 figures/km_8group/ 下每个 comp 文件本身就是完整的一行（1x2，2634x1527，
已含 HR/CI/P/中位 OS/风险人数表），所以拼版 = 竖向堆叠 4 个文件。
"""
import os
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
from figure_utils import UG7, vstack

KM = os.path.join(UG7, "figures", "km_8group")

ROWS = [
    # (原版行, 配对, 文件) —— 2026-08-14 面板重组（Task N2 / A2 裁决）：
    # 旧 D（HAIC deferred I vs HAIC concurrent I+T，comp16）移入补充材料；
    # 新增 C（HAIC deferred I vs HAIC deferred I+T，comp17）顶替其位置。
    ("A", "HAIC concurrent I vs HAIC deferred I",     "09_km_comp08_HAIC_I_concurrent_vs_HAIC_then_I.png"),
    ("B", "HAIC concurrent I+T vs HAIC deferred I+T", "27_km_comp26_HAIC_I_T_concurrent_vs_HAIC_then_I_T.png"),
    ("C", "HAIC deferred I vs HAIC deferred I+T",     "18_km_comp17_HAIC_then_I_vs_HAIC_then_I_T.png"),
    ("D", "HAIC concurrent I vs HAIC concurrent I+T", "12_km_comp11_HAIC_I_concurrent_vs_HAIC_I_T_concurrent.png"),
]

if __name__ == "__main__":
    print("Figure 3 — PSM 头对头 OS")
    # 每个源文件自带 "Comparison N:" 大标题与面板内 A/B 字母，予以保留（信息量更大）；
    # 行标号由本脚本另加在左上角。与原版的差异见 PANEL_MAP.md。
    vstack([os.path.join(KM, f) for _, _, f in ROWS], "Figure3", row_letters=True)
