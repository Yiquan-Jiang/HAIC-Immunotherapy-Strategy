#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Step 3 - House-style KM: SYSUCC vs multi-center External concurrent cohort.
Matches 01_survival_comparison/03_kaplan_meier_curves.py style
(6.0x6.5, risk table, bottom-right stats box, Okabe-Ito palette)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test

import os
import sys

# 八组命名单一真相源（全称：KM 标题横向空间充裕）
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
from group_names import GROUP_FULL
OD = EXTERNAL_DIR
d = pd.read_csv(f"{OD}/data/pooled_concurrent_highrisk.csv")
hr = pd.read_csv(f"{OD}/results/hr_summary.csv").set_index("estimand")
d["os_mo"] = d.os_days / 30.4375

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 12,
    "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 8,
    "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 3.5, "ytick.major.size": 3.5,
    "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.grid": False,
})
STATS_BOX = dict(boxstyle="round,pad=0.4", facecolor="white",
                 edgecolor="#CCCCCC", alpha=0.95, linewidth=0.5)
RISK_TIMES = [0, 12, 24, 36]
XLIM = 36
COHORTS = [
    ("SYSUCC",   "SYSUCC concurrent",    "#D55E00", "-"),
    ("External", "FAH-SYSU concurrent",  "#0072B2", "--"),
]

fig = plt.figure(figsize=(6.0, 6.5))
gs = fig.add_gridspec(2, 1, height_ratios=[4.0, 1.5], hspace=0.04)
ax_km = fig.add_subplot(gs[0])
ax_risk = fig.add_subplot(gs[1])

kmfs = {}
for key, label, color, ls in COHORTS:
    sub = d[d.cohort == key]
    kmf = KaplanMeierFitter().fit(sub.os_mo, sub.os_event, label=label)
    kmfs[key] = kmf
    n = int(kmf.event_table["at_risk"].iloc[0])
    t = kmf.survival_function_.index.values
    s = kmf.survival_function_.iloc[:, 0].values
    lo = kmf.confidence_interval_.iloc[:, 0].values
    hi = kmf.confidence_interval_.iloc[:, 1].values
    ax_km.step(t, s, where="post", color=color, linewidth=1.8, linestyle=ls,
               label=f"{label} (n={n:,})")
    ax_km.fill_between(t, lo, hi, step="post", alpha=0.08, color=color)

ax_km.set_xlim(0, XLIM); ax_km.set_ylim(-0.02, 1.05)
ax_km.set_ylabel("Overall Survival Probability")
ax_km.set_title(f"{GROUP_FULL['HAIC+I+T_concurrent']}:\n"
                 "SYSUCC vs FAH-SYSU (external-centre benchmark)",
                fontweight="bold", pad=8)
ax_km.set_xticks(RISK_TIMES)
ax_km.yaxis.set_major_locator(mticker.MultipleLocator(0.2))
ax_km.legend(loc="upper right", handlelength=2.0, fontsize=7.5)

# stats box (bottom-right): log-rank, three HR estimands, medians
sub_s, sub_e = d[d.cohort == "SYSUCC"], d[d.cohort == "External"]
lr = logrank_test(sub_e.os_mo, sub_s.os_mo, sub_e.os_event, sub_s.os_event)
p = lr.p_value
p_fmt = "P < 0.001" if p < 0.001 else f"P = {p:.3f}"
med_s = kmfs["SYSUCC"].median_survival_time_
med_e = kmfs["External"].median_survival_time_
def hl(name):
    r = hr.loc[name]
    return f"{r.HR_external_vs_sysucc:.2f} ({r.CI_low:.2f}–{r.CI_high:.2f})"
lines = [
    f"Log-rank {p_fmt}",
    "HR FAH-SYSU vs SYSUCC (ref):",
    f"  Crude {hl('Crude')}",
    f"  IPTW-std. {hl('IPTW-standardized (ATT)')}",
    f"  Adjusted {hl('Case-mix adjusted (Cox)')}",
    f"Median OS: {med_s:.1f} vs {med_e:.1f} mo",
]
ax_km.text(0.97, 0.05, "\n".join(lines), transform=ax_km.transAxes,
           fontsize=7.0, va="bottom", ha="right", bbox=STATS_BOX)

# risk table
ax_risk.set_xlim(0, XLIM + 0.5); ax_risk.set_ylim(-0.8, len(COHORTS) + 0.2)
ax_risk.axis("off")
ax_risk.text(XLIM / 2, len(COHORTS) - 0.1, "No. at risk", ha="center", va="top",
             fontsize=9, color="#666666", style="italic")
for i, (key, label, color, ls) in enumerate(COHORTS):
    y = len(COHORTS) - i - 0.9
    et = kmfs[key].event_table
    for tp in RISK_TIMES:
        idx = et.index[et.index <= tp]
        n = int(et.loc[idx[-1], "at_risk"]) if len(idx) else 0
        ax_risk.text(tp, y, f"{n:,}", ha="center", va="center", fontsize=8,
                     color=color, fontweight="bold")
ax_risk.text(XLIM / 2, -0.65, "Time (months)", ha="center", va="center",
             fontsize=11, color="#333333")

fig.savefig(f"{OD}/figures/benchmark_concurrent.pdf", bbox_inches="tight", pad_inches=0.05)
fig.savefig(f"{OD}/figures/benchmark_concurrent.png", dpi=300, bbox_inches="tight", pad_inches=0.05)
print("[written] figures/benchmark_concurrent.{pdf,png}")
print(f"medians (mo): SYSUCC {med_s:.1f} | External {med_e:.1f} | log-rank p={p:.3f}")
