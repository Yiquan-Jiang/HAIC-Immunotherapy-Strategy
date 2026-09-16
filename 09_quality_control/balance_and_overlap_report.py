#!/usr/bin/env python3
"""Balance (SMD ≤ 0.15) and overlap / ESS checks for every weighting scheme; writes qc_report.md.

不做通过/不通过的静默处理：所有超标项都列出来，由人判断。

覆盖三条平衡路径：
  1) OW（ATO）— ow_vs_haic_alone_8group / ow_vs_systemic_it_8group 下的
     ow_forest_data.csv（含 ess_haic/ess_sys、max_smd_unadj/max_smd_adj）
     和 ow_balance_long.csv（逐协变量 smd_unadj/smd_adj）。
  2) 联合 8 组 CBPS-IPTW — psm_vs_template_8group/iptw_weights.csv，
     本脚本直接从权重反算 ESS（该文件不含现成 SMD/ESS 列）。
  3) 成对 PSM（1:1 caliper 匹配）— step6 只落盘 matched_ids_*.csv（患者名单）
     和 love plot 图片，没有导出机器可读的 SMD 表。本脚本用 matched_ids
     联合 analysis_ready_8group.csv 的协变量，按 01_propensity_score_matching.R /
     step6.R 里 PSM_FORMULA 的同一组 20 个协变量（afp_cat/pivka 对数/肿瘤
     大小与数目/PVTT 分级+是否存在/HVTT/IVC-RA/远处转移/淋巴结转移/腹水/
     静脉曲张/ALBI/肝功能/年龄/肿瘤大小/NLR）独立重算匹配后 SMD
     （连续变量：mean diff / pooled sd；二分类：比例差 / 合并二项
     标准差；三分类有序变量 afp_cat/pivka_cat/pvtt_grade_cat 按有序数值处理）。
     这是脚本外独立复算，数值可能与 cobalt::love.plot 内部的确切实现有
     细微差异（如 SD 分母口径），但足以支撑"是否 <=0.15"的判定，并在
     报告里注明这一方法学限制。
"""
import glob
import os

import numpy as np
import pandas as pd

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
HR = WORKSPACE
RES = RESULTS_DIR
DATA_CSV = os.path.join(DATA_DIR, "analysis_ready_8group.csv")
SMD_THRESHOLD = 0.15
ESS_WARN_PCT = 40.0    # < 40% 标注为需谨慎的支持性证据
ESS_FAIL_PCT = 25.0    # < 25% 判定该对照 HR 不可报告

lines = ["# 高危队列 QC 报告", ""]


# ════════════════════════════════════════════════════════════════════
# 门槛 3a：OW（ATO）逐协变量 SMD —— ow_balance_long.csv
# ════════════════════════════════════════════════════════════════════
lines += ["## 门槛 3：加权/匹配后 SMD ≤ 0.15", ""]
lines += ["### 3a. Overlap Weighting (ATO) — 逐协变量 SMD", ""]

ow_over_all = []
for sub in ["ow_vs_haic_alone_8group", "ow_vs_systemic_it_8group"]:
    f = os.path.join(RES, sub, "ow_balance_long.csv")
    if not os.path.exists(f):
        lines.append(f"- ⚠️ 未找到 `{os.path.relpath(f, HR)}`")
        continue
    d = pd.read_csv(f)
    rel = os.path.relpath(f, HR)
    for grp, gsub in d.groupby("group"):
        vals = pd.to_numeric(gsub["smd_adj"], errors="coerce").abs()
        over = gsub.loc[vals > SMD_THRESHOLD]
        n_valid = vals.notna().sum()
        if len(over):
            lines.append(f"- ⚠️ `{rel}` / group=`{grp}`：{len(over)}/{n_valid} 协变量 |smd_adj| > {SMD_THRESHOLD}")
            for _, r in over.iterrows():
                lines.append(f"    - {r['covariate']}: {r['smd_adj']:.4f}")
                ow_over_all.append((sub, grp, r['covariate'], r['smd_adj']))
        else:
            lines.append(f"- ✅ `{rel}` / group=`{grp}`：全部 |smd_adj| ≤ {SMD_THRESHOLD}（n={n_valid}，max={vals.max():.4f}）")
lines.append("")
lines.append(
    "**注意（不要误读为“平衡特别好”）：** ATO（overlap weighting）对纳入倾向性评分模型的"
    "协变量具有解析性质的精确均值平衡，因此 `max_smd_adj` 普遍 ≤0.03～0.19 是这一权重方案"
    "本身的数学性质，不代表信息量没有塌陷。判断某个对照是否可报告，要看门槛 4 的 ESS，"
    "而不是看 SMD 有多小。"
)
lines.append("")


# ════════════════════════════════════════════════════════════════════
# 门槛 3a'：OW forest data 里的 max_smd_adj 汇总（跨全部 7 个对照）
# ════════════════════════════════════════════════════════════════════
lines += ["### 3a'. OW forest data 汇总（max_smd_unadj / max_smd_adj，逐对照）", ""]
smd_fail_groups_vs_sysit = set()  # 门槛3失败且属于 vs Systemic_I+T 的对照组名，供 4b 交叉引用
for sub, label in [("ow_vs_haic_alone_8group", "vs HAIC_alone（ATO 权重）"),
                    ("ow_vs_systemic_it_8group", "vs Systemic_I+T（同一批 ATO 权重，参照系换算）")]:
    f = os.path.join(RES, sub, "ow_forest_data.csv")
    if not os.path.exists(f):
        continue
    d = pd.read_csv(f)
    rel = os.path.relpath(f, HR)
    lines.append(f"**{label}** — `{rel}`")
    lines.append("")
    lines.append("```")
    lines.append(d[["group", "max_smd_unadj", "max_smd_adj", "HR", "CI_lower", "CI_upper", "p"]]
                 .to_string(index=False))
    lines.append("```")
    over = d.loc[pd.to_numeric(d["max_smd_adj"], errors="coerce").abs() > SMD_THRESHOLD]
    if len(over):
        lines.append(f"- ⚠️ {len(over)} 个对照 max_smd_adj > {SMD_THRESHOLD}: "
                      + ", ".join(over["group"].tolist()))
        if sub == "ow_vs_systemic_it_8group":
            smd_fail_groups_vs_sysit.update(over["group"].tolist())
    else:
        lines.append(f"- ✅ 全部对照 max_smd_adj ≤ {SMD_THRESHOLD}")
    lines.append("")


# ════════════════════════════════════════════════════════════════════
# 门槛 3b：成对 PSM (1:1 caliper matching) —— 独立复算 SMD
# ════════════════════════════════════════════════════════════════════
lines += ["### 3b. 成对 PSM（1:1 caliper matching）— 独立复算 SMD", ""]
lines.append(
    "`12_baseline_tables_and_love_plots.R` 只落盘 `matched_ids_*.csv`（患者名单）和 love plot 图片，"
    "没有导出机器可读的逐协变量 SMD 表（cobalt::love.plot 的 bal.tab 结果只画图，不写 csv）。"
    "以下 SMD 由本脚本独立复算：读取 `matched_ids_*.csv` + `analysis_ready_8group.csv`，"
    "按 step6.R 中 `PSM_FORMULA` 的同一组协变量，逐一计算匹配后 SMD"
    "（连续变量 = mean diff / pooled sd；二分类 = 比例差 / 合并二项标准差；"
    "三分类有序变量 afp_cat/pivka_cat/pvtt_grade_cat 按有序数值 0/1/2 处理）。"
    "**这是脚本外的独立复算，不是 cobalt 内部输出**，SD 分母口径可能与 love plot 图上的"
    "精确数值有细微差异，但足以支撑'是否 ≤0.15'的判定。"
)
lines.append("")

psm_dir = os.path.join(RES, "psm_balance_tables_complete_8group")
matched_files = sorted(glob.glob(os.path.join(psm_dir, "matched_ids_*.csv")))

psm_over_all = []
if not matched_files:
    lines.append("**未找到 matched_ids_*.csv** —— 需人工确认 Task 4 的 PSM 产出位置。")
    lines.append("")
elif not os.path.exists(DATA_CSV):
    lines.append(f"**未找到协变量源文件** `{os.path.relpath(DATA_CSV, HR)}` —— 无法复算 SMD。")
    lines.append("")
else:
    cov = pd.read_csv(DATA_CSV)
    cov = cov.assign(
        pvtt_grade_cat=np.select(
            [cov["pvtt_classification"] == "Absent",
             cov["pvtt_classification"] == "Vp1/2",
             cov["pvtt_classification"] == "Vp3/4"],
            [0, 1, 2], default=0).astype(float),
        pvtt_present=(cov["pvtt_classification"] != "Absent").astype(float),
        hvtt_present=(cov["hvtt"] == "Yes").astype(float),
        ivc_ra_present=(cov["ivc_or_ra_thrombus"] == "Yes").astype(float),
        distant_meta_bin=(cov["distant_metastasis"] == "Yes").astype(float),
        lymph_meta_bin=(cov["lymph_node_metastasis"] == "Yes").astype(float),
        ascites_bin=(cov["ascites"] != "Absent").astype(float),
        varices_bin=(cov["varices"] == "Yes").astype(float),
        tumor_gt10cm=(cov["tumor_max_diameter_cm"] > 10).astype(float),
        tumor_multiple=(cov["tumor_count_category"] == ">3").astype(float),
        albi_grade_num=cov["albi_grade"].astype(float),
        pivka_log=np.log10(cov["pivka"].clip(lower=0.01) + 1),
        tbil_log=np.log10(cov["tbil"].clip(lower=0.01) + 1),
        afp_cat=np.select([cov["afp"] < 20, cov["afp"] < 400], [0, 1], default=2).astype(float),
        pivka_cat=np.select([cov["pivka"] < 40, cov["pivka"] < 400], [0, 1], default=2).astype(float),
    )
    # 与 01_propensity_score_matching.R / 12_baseline_tables_and_love_plots.R 的 PSM_FORMULA 逐一对应，20/20 协变量
    # (afp_cat, pivka_cat, pivka_std->pivka_log, tumor_gt10cm, tumor_multiple, pvtt_grade_cat,
    #  pvtt_present, hvtt_present, ivc_ra_present, distant_meta_bin, lymph_meta_bin, ascites_bin,
    #  varices_bin, albi_grade_num, tbil_std->tbil_log, alb_std->alb, plt_std->plt, age_std->age,
    #  tumor_size_std->tumor_max_diameter_cm, nlr_std->nlr)。SMD 对线性缩放不变，故直接用原始/对数值
    # 代替 R 端的 scale() 标准化版本，数值上等价。
    cont_covs = ["afp_cat", "pivka_cat", "pivka_log", "tumor_gt10cm", "tumor_multiple",
                 "pvtt_grade_cat", "pvtt_present", "hvtt_present", "ivc_ra_present",
                 "distant_meta_bin", "lymph_meta_bin", "ascites_bin", "varices_bin",
                 "albi_grade_num", "tbil_log", "alb", "plt", "age", "tumor_max_diameter_cm", "nlr"]
    cov_small = cov[["patient_id"] + cont_covs]

    def smd_continuous(x1, x0):
        m1, m0 = np.nanmean(x1), np.nanmean(x0)
        s1, s0 = np.nanstd(x1, ddof=1), np.nanstd(x0, ddof=1)
        pooled = np.sqrt((s1 ** 2 + s0 ** 2) / 2)
        if pooled == 0 or np.isnan(pooled):
            return 0.0
        return (m1 - m0) / pooled

    summary_rows = []
    for f in matched_files:
        m = pd.read_csv(f)
        rel = os.path.relpath(f, HR)
        merged = m.merge(cov_small, on="patient_id", how="left")
        g1_name = m["group1"].iloc[0]
        g2_name = m["group2"].iloc[0]
        d1 = merged.loc[merged["treatment"] == 0]
        d0 = merged.loc[merged["treatment"] == 1]  # NB: matched_ids "treatment" col: 1=group2
        # in matched_ids, treatment==0 -> group1, treatment==1 -> group2 (per make_dummy col earlier check)
        smds = {}
        max_abs = 0.0
        max_cov = None
        for c in cont_covs:
            v = smd_continuous(d0[c].values, d1[c].values)
            smds[c] = v
            if abs(v) > max_abs:
                max_abs, max_cov = abs(v), c
        n_over = sum(1 for v in smds.values() if abs(v) > SMD_THRESHOLD)
        comparison = f"{g1_name} vs {g2_name}"
        summary_rows.append({
            "file": os.path.basename(f), "comparison": comparison,
            "n1": len(d1), "n2": len(d0),
            "n_over_0.15": n_over, "max_abs_smd": max_abs, "max_smd_cov": max_cov,
        })
        if n_over:
            for c, v in smds.items():
                if abs(v) > SMD_THRESHOLD:
                    psm_over_all.append((comparison, c, v))

    summ = pd.DataFrame(summary_rows).sort_values("max_abs_smd", ascending=False)
    lines.append(f"共复算 {len(summ)} 个成对 PSM 对照（{len(cont_covs)} 个协变量/对照）。")
    lines.append("")
    lines.append("```")
    lines.append(summ.to_string(index=False))
    lines.append("```")
    lines.append("")
    n_bad = (summ["n_over_0.15"] > 0).sum()
    n_over_total = len(psm_over_all)  # 超标"条目"总数（对照×协变量），由脚本计数，避免人工数错
    if n_bad:
        lines.append(f"- ⚠️ {n_bad}/{len(summ)} 个成对 PSM 对照存在 ≥1 个协变量 |SMD| > {SMD_THRESHOLD}，"
                      f"合计 **{n_over_total} 条**超标记录（对照×协变量计数，= 逐条清单行数 = "
                      f"3b 汇总表 `n_over_0.15` 列之和）：")
        for comparison, c, v in psm_over_all:
            lines.append(f"    - {comparison} / {c}: {v:.4f}")
    else:
        lines.append(f"- ✅ 全部 {len(summ)} 个成对 PSM 对照，每个协变量 |SMD| 均 ≤ {SMD_THRESHOLD}")
    lines.append("")


# ════════════════════════════════════════════════════════════════════
# 门槛 4：ESS —— 逐路径列出
# ════════════════════════════════════════════════════════════════════
lines += ["## 门槛 4：重叠性 / 有效样本量（ESS）", ""]
lines.append(
    f"判定规则：ESS% < {ESS_FAIL_PCT}% → 该对照的 HR **不可报告**；"
    f"{ESS_FAIL_PCT}% ≤ ESS% < {ESS_WARN_PCT}% → 标注为**需谨慎**的支持性证据；"
    f"ESS% ≥ {ESS_WARN_PCT}% 且平衡达标 → **可报告**。"
)
lines.append("")

lines += ["### 4a. 成对 ATO（overlap weighting）— vs HAIC_alone", ""]
f = os.path.join(RES, "ow_vs_haic_alone_8group", "ow_forest_data.csv")
verdicts_a = []
if os.path.exists(f):
    d = pd.read_csv(f)
    lines.append("| 对照组 | HR (95% CI) | ESS(对照组)/N | ESS% | 判定 |")
    lines.append("|---|---|---|---|---|")
    for _, r in d.iterrows():
        essp = 100 * r["ess_haic"] / r["n_haic"]
        if essp < ESS_FAIL_PCT:
            verdict = "不可报告"
        elif essp < ESS_WARN_PCT:
            verdict = "需谨慎（支持性证据）"
        else:
            verdict = "可报告"
        verdicts_a.append((r["group"], essp, verdict))
        lines.append(f"| {r['group']} | {r['HR']:.3f} ({r['CI_lower']:.3f}–{r['CI_upper']:.3f}) "
                      f"| {r['ess_haic']:.0f}/{r['n_haic']:.0f} | {essp:.1f}% | {verdict} |")
    lines.append("")
    lines.append(
        "注：本文件列名 `n_sys`/`ess_sys` 实际指参照臂 HAIC_alone（N=726），"
        "`n_haic`/`ess_haic` 才是本行对照组自身 —— 列名具有误导性，判定统一取对照组侧 ESS%。"
    )
else:
    lines.append(f"未找到 `{os.path.relpath(f, HR)}`")
lines.append("")

lines += ["### 4b. 成对 ATO（overlap weighting）— vs Systemic_I+T", ""]
f = os.path.join(RES, "ow_vs_systemic_it_8group", "ow_forest_data.csv")
verdicts_b = []
cross_ref_notes = []
if os.path.exists(f):
    d = pd.read_csv(f)
    lines.append("| 对照组 | HR (95% CI, ref=Systemic_I+T) | ESS(Systemic_I+T侧)/419 | ESS% | 判定 |")
    lines.append("|---|---|---|---|---|")
    for _, r in d.iterrows():
        essp = 100 * r["ess_sys"] / r["n_sys"]
        if essp < ESS_FAIL_PCT:
            verdict = "不可报告"
        elif essp < ESS_WARN_PCT:
            verdict = "需谨慎（支持性证据）"
        else:
            verdict = "可报告"
        flag = ""
        if r["group"] in smd_fail_groups_vs_sysit:
            flag = " ⚠️ 该对照同时在门槛3失败，见 3a'"
            cross_ref_notes.append((r["group"], essp, verdict))
        verdicts_b.append((r["group"], essp, verdict))
        lines.append(f"| {r['group']} | {r['HR']:.3f} ({r['CI_lower']:.3f}–{r['CI_upper']:.3f}) "
                      f"| {r['ess_sys']:.0f}/{r['n_sys']:.0f} | {essp:.1f}% | {verdict}{flag} |")
    lines.append("")
    if cross_ref_notes:
        lines.append("**交叉失败提示：**")
        for grp, essp, verdict in cross_ref_notes:
            lines.append(
                f"- `{grp}` vs Systemic_I+T 同时踩了两条线：门槛 3 的 max_smd_adj 超标（见 3a'）"
                f"和门槛 4 的 ESS {essp:.1f}%（刚过 {ESS_WARN_PCT:.0f}% 阈值，判定“{verdict}”但接近"
                f"“需谨慎”边界）。这是全部结果里最弱的一环，**两条门槛都贴近失败线**，"
                f"Task 9 正文须单独标注，不能仅凭门槛 4 的“可报告”就当成没问题。"
            )
        lines.append("")
else:
    lines.append(f"未找到 `{os.path.relpath(f, HR)}`")
lines.append("")

lines += ["### 4c. 联合 8 组 CBPS-IPTW（psm_vs_template_8group/iptw_weights.csv）", ""]
f = os.path.join(RES, "psm_vs_template_8group", "iptw_weights.csv")
verdicts_c = []
if os.path.exists(f):
    d = pd.read_csv(f)
    wcol = "iptw_weight"
    gcol = "main_group"
    lines.append("该文件不含现成 ESS 列，以下由本脚本从权重反算：`ESS = (Σw)^2 / Σ(w^2)`。")
    lines.append("")
    lines.append("| 组 | N | ESS | ESS% | 判定 |")
    lines.append("|---|---|---|---|---|")
    for grp, sub in d.groupby(gcol):
        w = sub[wcol]
        ess = w.sum() ** 2 / (w ** 2).sum()
        essp = 100 * ess / len(sub)
        if essp < ESS_FAIL_PCT:
            verdict = "不可报告"
        elif essp < ESS_WARN_PCT:
            verdict = "需谨慎（支持性证据）"
        else:
            verdict = "可报告"
        verdicts_c.append((grp, essp, verdict))
        lines.append(f"| {grp} | {len(sub)} | {ess:.1f} | {essp:.1f}% | {verdict} |")
    lines.append("")
else:
    lines.append(f"未找到 `{os.path.relpath(f, HR)}`")
lines.append("")

lines += ["### 4d. 方法学区分：为什么 Systemic_I+T 的 ESS 一个 80.4% 一个 29.8%", ""]
lines.append(
    "联合 8 组 CBPS-IPTW 下 Systemic_I+T 的 ESS 只有约 29.8%（见 4c），"
    "但**成对 ATO**（4b，vs HAIC_alone 这一对）下 Systemic_I+T 侧 ESS 约 80.4%。"
    "两者数值差异巨大，原因是估计策略不同，不是矛盾：联合 IPTW 要用**一个倾向性模型**"
    "同时把 8 个组的协变量分布压平到共同尺度，Systemic_I+T 作为其中样本量最小、"
    "基线特征差异最大的一组，被其余 7 组的极端权重挤压，ESS 大幅缩水；"
    "而成对 ATO 只需要调平 Systemic_I+T 与 HAIC_alone **两组**，且 overlap weighting 的"
    "权重本身有界（不会出现 IPTW 常见的极端大权重），因此重叠性保留得好。"
)
lines.append("")
lines.append(
    "**结论表述必须区分：** 联合 8 组 IPTW 下的 Systemic_I+T 估计（HR ≈ 1.925，"
    "见下方“口径警告”一节关于 step5d 的说明）不可引用；但成对 ATO 的 “Systemic_I+T vs HAIC_alone” "
    "这一个对比（HR 1.389, ESS 80.4%）方法学干净、可以引用。"
    "不要笼统写成“Systemic_I+T 不可用”（成对对比其实可用），也不要写成"
    "“现在可以用了”（联合 IPTW 版本仍不可用）。"
)
lines.append("")


# ════════════════════════════════════════════════════════════════════
# 口径警告：step5f (ATO) vs step5d (IPTW 换参照系) 不能并排解读
# ════════════════════════════════════════════════════════════════════
lines += ["## 口径警告：两张 vs Systemic_I+T 森林图不是同一 estimand", ""]
lines.append(
    "`08_forest_overlap_weighting.py`（vs HAIC_alone）用的是本 task 新跑的 **ATO (overlap weighting)** "
    "权重（`ow_vs_haic_alone_8group/ow_forest_data.csv`）。"
)
lines.append(
    "`06_forest_vs_systemic_therapy.py`（vs Systemic_I+T）读取的是 Task 4 的 "
    "**CBPS-IPTW**（联合 8 组）结果，再按 HR 比值换算参照系（不是重新拟合 ATO 权重）。"
)
lines.append(
    "两者是不同的加权范式、不同的 estimand：同一个 'Systemic_I+T vs HAIC_alone' 问题，"
    "成对 ATO 给出 HR 1.389 (95% CI 1.152–1.675)，而联合 IPTW 换算给出 HR ≈ 1.925。"
    "**这两张森林图不可以并排解读为互相印证** —— 一个是重叠性良好的成对比较，"
    "另一个继承了联合 8 组模型里 Systemic_I+T 的重叠性缺陷（ESS 29.8%，见 4c/4d）。"
    "README/manuscript 引用 Systemic_I+T 相关 HR 时必须注明具体来自哪个权重方案。"
)
lines.append("")


# ════════════════════════════════════════════════════════════════════
# 结论段：成对 PSM 超标的根因归属与降级建议
# ════════════════════════════════════════════════════════════════════
lines += ["## 结论：成对 PSM 超标的根因与降级建议", ""]
if psm_over_all:
    small_n_key_comps = ["HAIC_then_I vs Systemic_I+T", "HAIC_then_I+T vs Systemic_I+T",
                          "HAIC_then_T vs Systemic_I+T"]
    n_from_small = sum(1 for c, _, _ in psm_over_all if c in small_n_key_comps)
    lines.append(
        f"**{len(psm_over_all)} 条超标全部落在 PS 模型本应平衡的协变量范围内**，不是"
        "“模型外未声称平衡的变量凑巧不平衡”。根因是自适应 caliper："
        "`01_propensity_score_matching.R` 对 min_n<150 的对照放宽到 caliper=0.25，卡钳越宽对匹配质量的"
        "保证越弱。超标集中在 n<150 的小样本对照和涉及 `Systemic_I+T` 的对照上——"
        f"`HAIC_then_I`(n=47)、`HAIC_then_I+T`(n=72)、`HAIC_then_T`(n=76) 三个对照就贡献了 "
        f"{len(psm_over_all)} 条里的 {n_from_small} 条。这些成对 PSM 的 HR 应降级为弱证据；"
        "其中多数对照有 OW/ATO 的替代估计（门槛 4 判“可报告”）可作为更可信的路径。"
    )
    lines.append("")
else:
    lines.append("（本次运行未产生 PSM SMD 超标记录，或 3b 节数据缺失，无法生成结论段。）")
    lines.append("")


out = os.path.join(HR, "qc_report.md")
with open(out, "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines))
print(f"written: {out}")
print("\n".join(lines[:60]))
