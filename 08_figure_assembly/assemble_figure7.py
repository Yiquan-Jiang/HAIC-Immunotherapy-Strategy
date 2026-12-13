# -*- coding: utf-8 -*-
"""Target trial emulation figure: one row per cohort (A-D), KM (left) and RMST differences (right).

A, B and D come from 01_tte_engine.R, C (time zero = first ICI dose) from 03_tte_cohort_c_first_ici.R; the panels
are drawn by 02_tte_figures.py. Sensitivity forests stay in the supplement.
"""
import os
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
from figure_utils import TTE, hstack, stack_images

B = os.path.join(TTE, "output", "step3_tte", "IT_RULES_R_cohorts")
COHORTS = [("A", "cohort_7group_psm02"), ("B", "cohort_3matched"),
           ("C", "cohort_C_ici_t0"), ("D", "cohort_adaptiveI_vs_triplet")]

if __name__ == "__main__":
    print("Figure 7 — TTE")
    rows = [hstack([os.path.join(B, c, "R_Fig1_KM_full.png"),
                    os.path.join(B, c, "R_Fig2_forest.png")]) for _, c in COHORTS]
    stack_images(rows, [l for l, _ in COHORTS], "Figure7")
