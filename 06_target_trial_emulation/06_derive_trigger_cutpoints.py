#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""从 RCS 交叉点导出 TTE 决策规则的切点，并核对脚本内的硬编码值。

## 为什么有这个脚本

发表稿的八个切点（PLR>98.7/102.4、AFP<40%/32.5%、PIVKA<51.2%/45.6%）在归档中
**没有任何可复现来源**：route A 的交叉点对不上，route B 当时根本不输出交叉点文件。
逐个比对还发现它们**混用了不同的 HR 参考线**（见 COMPARISON.md §16.3）。

规则的演化：
  第三期  全队列 route A（PSM + 未加权 Cox）/ total_os / HR = 1.0
  E2      改为本队列自身的 route A 交叉点（作者 2026-08-13）
  **E3**  改为 **route B**（composite 队列 + IPTW 加权 Cox）/ total_os / HR = 1.0
          （作者 2026-08-31）

## E3 为什么换到 route B

补充材料 Section 4 的 Figure S5 画的就是 route B，而规则取自 route A，
两者的 HR=1.0 交叉点在六个面板里有五个对不上（最大差 15.5 个百分点，
I+T 臂的 PLR 变化率 −23% vs −38.5%）。读者会直接把图上的黑色标注当成阈值。
E3 让规则与读者能看到的那张图**取自同一个模型**，从而自洽。
代价是 route B 的 IPTW 权重由 cv.glmnet 估计，复现依赖 make_panel 里的
set.seed(42)；该脚本消费的 CSV 由出图脚本本身写出，故图与切点永远同源。

选 HR=1.0 而非 0.85：1.0 是无效应边界、无需人为设定。

**静态 pre-IT PLR 规则自 E3 起全面停用**（作者 2026-08-31），四个队列只用
AFP / PIVKA-II / PLR 三条 pre-IT 变化率规则，故本脚本不再核对 plr_trigger。

切点与被检验的效应来自同一批数据，循环性是已知且被接受的局限，
须在 Methods 与 Limitations 中明写。

用法：python3 build/06_derive_trigger_cutpoints.py
"""
import os
import re
import sys

import pandas as pd

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
HERE = os.path.dirname(os.path.abspath(__file__))

CROSS_CSV = os.path.join(OUTPUT_DIR, "step1_rcs_interaction", "afp_pivka_composite",
                         "publication_figures", "rcs_iptw_crosspoints.csv")
RULES_R = os.path.join(HERE, "01_tte_engine.R")
RULES_R_NOPSM = os.path.join(HERE, "sensitivity_no_psm", "01_tte_engine_no_psm.R")

TIMESCALE = "total_os"
HR_REF_COL = "cross1_hr10"          # HR = 1.0 交叉点

# TTE 队列 → route B 的处理列：治疗方案须一致
ARMS = {
    "trt_haic_then_i":  ("cohort_7group_psm02 / cohort_adaptiveI_vs_triplet / cohort D 臂 1",
                         "HAIC alone vs HAIC → ICI"),
    "trt_haic_then_it": ("cohort_3matched / cohort D 臂 2",
                         "HAIC alone vs HAIC → ICI + antiangiogenic"),
}
VARS = [("afp_change_pre_it",   "afp_trigger_pct",     "pre-IT 变化率 (%)"),
        ("pivka_change_pre_it", "pivka_trigger_pct",   "pre-IT 变化率 (%)"),
        ("plr_change_pre_it",   "plr_chg_trigger_pct", "pre-IT 变化率 (%)")]

# 静态 pre-IT PLR 规则自 E3 起停用；三处配置必须写成 Inf。
DISABLED_STATIC = ["plr_trigger", "it_plr_trigger"]


def fail(msg):
    sys.exit("FAIL: " + msg)


def load():
    if not os.path.isfile(CROSS_CSV):
        fail(f"缺少 {CROSS_CSV}\n"
             "先跑 rcs_interaction/publication_figures/12_publication_panels_iptw.R")
    d = pd.read_csv(CROSS_CSV)
    d = d[d["timescale"] == TIMESCALE]
    return d.set_index(["trt_col", "variable"])


def main():
    print(f"来源：route B（composite + IPTW，Fig S5 同一模型）/ {TIMESCALE} / {HR_REF_COL}")
    print(f"      {os.path.relpath(CROSS_CSV, WORKSPACE)}\n")

    src = load()
    derived = {}
    for arm, (cohorts, label) in ARMS.items():
        print(f"{arm}  ({label})\n      → TTE 队列 {cohorts}")
        for var, rname, note in VARS:
            if (arm, var) not in src.index:
                fail(f"{arm}/{var} 不在交叉点表中")
            row = src.loc[(arm, var)]
            val = row[HR_REF_COL]
            if pd.isna(val):
                fail(f"{arm}/{var} 无 HR=1.0 交叉点（曲线未穿过 1.0）")
            n_cross = int(row["n_cross_hr10"])
            flag = "  ⚠ 双交叉点，取下穿点（见局限性）" if n_cross > 1 else ""
            derived[(arm, rname)] = round(float(val), 4)
            print(f"      {rname:<20} = {val:>9.4f}   [{note}]{flag}")
        print()

    # 与两个 R 脚本中的硬编码值核对
    bad = []
    for rules_path in (RULES_R, RULES_R_NOPSM):
        txt = open(rules_path).read()
        fname = os.path.basename(rules_path)
        blocks = re.split(r"cohort_\w+\s*=\s*list\(", txt)[1:]
        names = re.findall(r"(cohort_\w+)\s*=\s*list\(", txt)
        if not blocks:
            fail(f"在 {fname} 中找不到任何 cohort 配置块")
        for name, blk in zip(names, blocks):
            # 末个块会一直延伸到文件尾，把 ENV_KEYS、函数默认值和 cfg$ 引用都吞进来；
            # 截到配置 list 的收尾行为止。
            end = blk.find("\n  )")
            if end != -1:
                blk = blk[:end]
            # 主脚本的 I+T 队列叫 cohort_3matched，no-PSM 分支叫 cohort_full_HthenIT_*
            is_it = name == "cohort_3matched" or "HthenIT" in name
            arm = "trt_haic_then_it" if is_it else "trt_haic_then_i"
            for _, rname, _ in VARS:
                # it_ 前缀的同名变量是裸名的父串，用词边界锚定
                m = re.search(rf"(?<![a-z_]){rname}\s*=\s*(-?[\d.]+|Inf|NA_real_)", blk)
                if not m:
                    fail(f"{fname}/{name} 中找不到 {rname}")
                got, exp = float(m.group(1)), derived[(arm, rname)]
                if abs(got - exp) > 0.01:
                    bad.append(f"{fname}/{name}.{rname}: 脚本 {got} vs 推导 {exp}")
            # cohort D 的第二臂
            if name == "cohort_deferredI_vs_deferredIT":
                for _, rname, _ in VARS:
                    it_name = "it_" + rname
                    m = re.search(rf"{it_name}\s*=\s*(-?[\d.]+|Inf|NA_real_)", blk)
                    if not m:
                        fail(f"{fname}/{name} 中找不到 {it_name}")
                    got = float(m.group(1))
                    exp = derived[("trt_haic_then_it", rname)]
                    if abs(got - exp) > 0.01:
                        bad.append(f"{fname}/{name}.{it_name}: 脚本 {got} vs 推导 {exp}")
            # 静态 PLR 必须已停用
            for rname in DISABLED_STATIC:
                for m in re.finditer(rf"^\s+{rname}\s*=\s*([^,\n]+)", blk, re.M):
                    lit = m.group(1).strip()
                    if lit != "Inf":
                        bad.append(f"{fname}/{name}.{rname}: 应为 Inf（E3 停用静态 PLR），实为 {lit}")

    if bad:
        fail("硬编码值与推导值不符：\n  " + "\n  ".join(bad))
    print("✅ 两个 TTE 脚本的全部切点与 route B 推导值一致，静态 pre-IT PLR 规则均已停用")


if __name__ == "__main__":
    main()
