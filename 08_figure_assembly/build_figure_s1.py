#!/usr/bin/env python3
"""Supplementary Figure S1 for the high-risk cohort.

Three panels from `02_haic_to_antiangiogenic_interval.R` plus a conversion-therapy
Sankey drawn here, composed into one figure.

Classification rules:

  curative endpoint  : first Resection or Ablation event after first HAIC,
                       whichever comes first
  immunotherapy phase: "During HAIC" if the first immunotherapy started no more
                       than 21 days after the last HAIC session — one cycle
                       interval — otherwise "Maintenance"
"""
import argparse
import os

import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from PIL import Image

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
SWIMMER = os.path.join(PUBLICATION_COHORTS_DIR, "00_swimmer_plot_events.csv")
THREE_PANEL = os.path.join(FIGURES_DIR, "haic_then_i_immuno_to_target_interval.png")
OUT_DIR = PUBLICATION_FIGURES_DIR

# 八组命名单一真相源（全称：Sankey 标题横向空间充裕）
from group_names import GROUP_FULL

GRACE_DAYS = 21
PHASES = ["During HAIC", "Maintenance"]
ENDPOINTS = ["Resection", "Ablation", "No curative event"]

C_PHASE = {"During HAIC": "#1B4332", "Maintenance": "#95D5B2"}
C_END = {"Resection": "#C1443C", "Ablation": "#E8912A", "No curative event": "#C9C9C9"}


def classify(analysis_ready):
    sw = pd.read_csv(SWIMMER, low_memory=False)
    sw["start_date"] = pd.to_datetime(sw["start_date"], errors="coerce")
    ar = pd.read_csv(analysis_ready, usecols=["patient_id", "main_group"])
    pids = sorted(ar.loc[ar["main_group"] == "HAIC_then_I", "patient_id"])
    s = sw[sw["patient_id"].isin(pids)]

    last_haic = (s[s["treatment_category"].isin(["HAIC", "HAIC+TACE"])]
                 .groupby("patient_id")["start_date"].max())
    first_it = s[s["treatment_category"] == "Immunotherapy"].groupby("patient_id")["start_date"].min()
    first_res = s[s["treatment_category"] == "Resection"].groupby("patient_id")["start_date"].min()
    first_abl = s[s["treatment_category"] == "Ablation"].groupby("patient_id")["start_date"].min()

    d = pd.DataFrame(index=pids)
    d["last_haic"], d["first_it"] = last_haic, first_it
    d["res"], d["abl"] = first_res, first_abl
    d["phase"] = np.where(d["first_it"] <= d["last_haic"] + pd.Timedelta(days=GRACE_DAYS),
                          "During HAIC", "Maintenance")

    def endpoint(r):
        if pd.notna(r["res"]) and pd.notna(r["abl"]):
            return "Resection" if r["res"] <= r["abl"] else "Ablation"
        if pd.notna(r["res"]):
            return "Resection"
        if pd.notna(r["abl"]):
            return "Ablation"
        return "No curative event"

    d["endpoint"] = d.apply(endpoint, axis=1)
    return d


def draw_sankey(d, path):
    n = len(d)
    left = [(p, int((d["phase"] == p).sum())) for p in PHASES]
    right = [(e, int((d["endpoint"] == e).sum())) for e in ENDPOINTS]
    flows = {(p, e): int(((d["phase"] == p) & (d["endpoint"] == e)).sum())
             for p in PHASES for e in ENDPOINTS}

    fig, ax = plt.subplots(figsize=(6.6, 5.6), dpi=300)
    ax.set_xlim(-3.2, 13.4)
    # bars occupy [0, n]; everything above is reserved for the headers so the
    # title can never land on a ribbon
    ax.set_ylim(-n * 0.04, n * 1.30)
    ax.axis("off")

    gap = n * 0.035
    bar_w, x_l, x_r = 0.9, 1.0, 8.1

    def stack(items, x, colours):
        tops, y = {}, n + gap * (len(items) - 1)
        for name, cnt in items:
            y -= cnt
            tops[name] = (y, cnt)
            ax.add_patch(Rectangle((x, y), bar_w, cnt, facecolor=colours[name],
                                   edgecolor="white", lw=1.2, zorder=3))
            y -= gap
        return tops

    lt = stack(left, x_l, C_PHASE)
    rt = stack(right, x_r, C_END)

    l_cur = {p: lt[p][0] + lt[p][1] for p in PHASES}
    r_cur = {e: rt[e][0] + rt[e][1] for e in ENDPOINTS}
    for e in ENDPOINTS:
        for p in PHASES:
            w = flows[(p, e)]
            if not w:
                continue
            y0, y1 = l_cur[p] - w, r_cur[e] - w
            l_cur[p], r_cur[e] = y0, y1
            t = np.linspace(0, 1, 200)
            smooth = 3 * t ** 2 - 2 * t ** 3
            xs = x_l + bar_w + t * (x_r - x_l - bar_w)
            lo = (y0 + w) + smooth * ((y1 + w) - (y0 + w))
            hi = y0 + smooth * (y1 - y0)
            ax.fill_between(xs, hi, lo, color=C_END[e], alpha=0.45, lw=0, zorder=2)

    # Labels always sit outside their box: the bars are far narrower than the
    # longest label, so anything placed inside gets clipped.
    def label(x, y, cnt, txt, side):
        if side == "left":
            ax.text(x - 0.28, y + cnt / 2, txt, ha="right", va="center",
                    color="#222222", fontsize=9.5, fontweight="bold", zorder=4)
        else:
            ax.text(x + bar_w + 0.28, y + cnt / 2, txt, ha="left", va="center",
                    color="#222222", fontsize=9.5, fontweight="bold", zorder=4)

    for name, (y, cnt) in lt.items():
        label(x_l, y, cnt, f"{name}\n{cnt} ({cnt / n * 100:.0f}%)", "left")
    for name, (y, cnt) in rt.items():
        label(x_r, y, cnt, f"{name}\n{cnt} ({cnt / n * 100:.1f}%)", "right")

    conv = int((d["endpoint"] != "No curative event").sum())
    ax.text(4.55, n * 1.28, f"Conversion Therapy Rate in the {GROUP_FULL['HAIC_then_I']} Group",
            ha="center", va="top", fontsize=12, fontweight="bold")
    ax.text(4.55, n * 1.20,
            f"n = {n}   |   Curative conversion {conv} ({conv / n * 100:.1f}%)",
            ha="center", va="top", fontsize=9, color="#555555")
    ax.text(x_l + bar_w / 2, n * 1.07, "Immunotherapy timing", ha="center",
            va="bottom", fontsize=10, fontweight="bold")
    ax.text(x_r + bar_w / 2, n * 1.07, "Curative endpoint", ha="center",
            va="bottom", fontsize=10, fontweight="bold")

    fig.savefig(path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return left, right, conv


def compose(sankey_path, out_stem):
    a, b = Image.open(THREE_PANEL), Image.open(sankey_path)
    h = max(a.height, b.height)
    a = a.resize((round(a.width * h / a.height), h), Image.LANCZOS)
    b = b.resize((round(b.width * h / b.height), h), Image.LANCZOS)
    pad = round(h * 0.02)
    canvas = Image.new("RGB", (a.width + pad + b.width, h), "white")
    canvas.paste(a, (0, 0))
    canvas.paste(b, (a.width + pad, 0))
    canvas.save(out_stem + ".png")
    canvas.convert("RGB").save(out_stem + ".pdf", "PDF", resolution=600)
    return canvas.size


def main():
    ap = argparse.ArgumentParser()
    ap.parse_args()

    d = classify(os.path.join(DATA_DIR, "analysis_ready.csv"))
    os.makedirs(OUT_DIR, exist_ok=True)
    sankey = os.path.join(OUT_DIR, "FigS1_conversion_sankey.png")
    left, right, conv = draw_sankey(d, sankey)
    size = compose(sankey, os.path.join(OUT_DIR, "FigureS1"))

    n = len(d)
    print(f"high-risk {GROUP_FULL['HAIC_then_I']}: n = {n}")
    for name, cnt in left:
        print(f"  {name:18s} {cnt:4d} ({cnt / n * 100:.0f}%)")
    for name, cnt in right:
        print(f"  {name:18s} {cnt:4d} ({cnt / n * 100:.1f}%)")
    print(f"  curative conversion {conv} ({conv / n * 100:.1f}%)")
    print(f"composed FigureS1.{{png,pdf}} {size}")


if __name__ == "__main__":
    main()
