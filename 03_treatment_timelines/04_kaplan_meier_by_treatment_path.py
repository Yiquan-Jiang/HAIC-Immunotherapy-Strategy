#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
HAIC_alone 组内 — IPTW 加权 KM 生存曲线
==========================================

在 km_by_treatment_path.py 的基础上，增加 IPTW 加权：
  1) 多分类 logistic 回归计算倾向评分（参考 01_propensity_score_matching.R 的 20 个匹配变量）
  2) 计算 IPTW 权重：w_i = 1 / PS(group_i)
  3) 加权 KM + 加权 log-rank 检验
  4) 输出加权前后 SMD 平衡表

两组分类方案：
  图1: 按 path_collapsed 分组（Top-6 + Other）
  图2: 4 组合并分类

输出:
  figures/km_haic_alone_paths/
    km_iptw_by_collapsed_path.pdf/png
    km_iptw_by_path_category.pdf/png
    km_iptw_by_collapsed_path_crude.pdf/png     未加权对照（同原版）
    km_iptw_by_path_category_crude.pdf/png      未加权对照（同原版）
  results/km_iptw/
    iptw_balance_collapsed.csv
    iptw_balance_category.csv
"""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
import os
import sys
import warnings
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from lifelines import KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test

warnings.filterwarnings('ignore', category=FutureWarning)

# ── 路径 ──────────────────────────────────────────────────────────────
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
BASE_DIR = WORKSPACE
DATA_DIR = os.path.join(BASE_DIR, 'data')
FIG_DIR  = os.path.join(BASE_DIR, 'figures', 'km_haic_alone_paths')
PATH_DIR = os.path.join(RESULTS_DIR, 'treatment_paths')
RES_DIR  = os.path.join(BASE_DIR, 'results', 'km_iptw')
os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(RES_DIR, exist_ok=True)

from palette import PATH_COLORS  # noqa: E402

# ── 全局样式 ──────────────────────────────────────────────────────────
plt.rcParams.update({
    'font.family':        'sans-serif',
    'font.sans-serif':    ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size':          10,
    'axes.labelsize':     11,
    'axes.titlesize':     12,
    'xtick.labelsize':     9,
    'ytick.labelsize':     9,
    'legend.fontsize':     8,
    'axes.linewidth':      0.8,
    'axes.spines.top':     False,
    'axes.spines.right':   False,
    'xtick.major.width':   0.8,
    'ytick.major.width':   0.8,
    'xtick.major.size':    3.5,
    'ytick.major.size':    3.5,
    'lines.linewidth':     2.0,
    'legend.frameon':      False,
    'legend.borderpad':    0.3,
    'legend.handlelength': 2.0,
    'savefig.dpi':        300,
    'savefig.bbox':       'tight',
    'savefig.pad_inches': 0.05,
    'pdf.fonttype':        42,
    'ps.fonttype':         42,
    'axes.grid':           False,
})

STATS_BOX  = dict(boxstyle='round,pad=0.4', facecolor='white',
                  edgecolor='#CCCCCC', alpha=0.95, linewidth=0.5)
RISK_TIMES = [0, 12, 24, 36]

# ── 配色 ──────────────────────────────────────────────────────────────

# 图1: path_collapsed Top-7 + Other
COLLAPSED_ORDER = [
    'HAIC', 'HAIC-RESECTION', 'HAIC-ABLATION',
    'HAIC-RESECTION-ABLATION', 'HAIC-TACE', 'Other',
]
# 颜色编码的是术式路径而非治疗策略时机 —— 按 swimmer 的同一裁决走中性音域：
# 灰蓝族＝未转化为根治的路径，紫灰族＝转化为根治性局部治疗的路径。
COLLAPSED_COLORS = {k: PATH_COLORS[k] for k in (
    'HAIC', 'HAIC-RESECTION', 'HAIC-ABLATION', 'TACE-HAIC',
    'HAIC-RESECTION-ABLATION', 'HAIC-TACE', 'Other',
)}
# 明度之外的第二层编码：同族三名成员用实线/虚线/点线区分，
# 让 7 条曲线即便打印成灰度、或在缩略图尺寸下也能逐条认出。
COLLAPSED_STYLES = {
    'HAIC':                    '-',
    'TACE-HAIC':               '--',
    'HAIC-TACE':               ':',
    'HAIC-RESECTION':          '-',
    'HAIC-ABLATION':           '--',
    'HAIC-RESECTION-ABLATION': ':',
    'Other':                   '-.',
}
COLLAPSED_LABELS = {
    'HAIC':                    'HAIC only',
    'HAIC-RESECTION':          'HAIC → Resection',
    'HAIC-ABLATION':           'HAIC → Ablation',
    'TACE-HAIC':               'TACE → HAIC',
    'HAIC-RESECTION-ABLATION': 'HAIC → Resection → Ablation',
    'HAIC-TACE':               'HAIC → TACE',
    'Other':                   'Other paths',
}

# 图2: 4 组合并分类
CATEGORY_ORDER = [
    'HAIC only', 'HAIC + Local curative', 'HAIC → TACE', 'Other paths',
]
CATEGORY_STYLES = {
    'HAIC only':             '-',
    'HAIC + Local curative': '-',
    'HAIC → TACE':           '--',
    'Other paths':           '-.',
}
CATEGORY_COLORS = {
    'HAIC only':             PATH_COLORS['cat_haic_only'],
    'HAIC + Local curative': PATH_COLORS['cat_local_curative'],
    'HAIC → TACE':           PATH_COLORS['cat_tace'],
    'Other paths':           PATH_COLORS['cat_other'],
}

# ── PSM 变量（与 01_propensity_score_matching.R 完全一致）───────────────────────
# 原始列名（从 analysis_ready.csv 中读取）
PSM_RAW_COLS = [
    'afp', 'pivka', 'tumor_max_diameter_cm', 'tumor_count_category',
    'pvtt_classification', 'hvtt', 'ivc_or_ra_thrombus',
    'distant_metastasis', 'lymph_node_metastasis',
    'ascites', 'varices', 'albi_grade',
    'tbil', 'alb', 'plt', 'nlr', 'age',
]

# 生成的协变量名（模拟 R 脚本中的变量工程）
PSM_COVARIATE_NAMES = [
    'afp_cat', 'pivka_cat', 'pivka_std',
    'tumor_gt10cm', 'tumor_multiple',
    'pvtt_grade_cat', 'pvtt_present', 'hvtt_present',
    'ivc_ra_present', 'distant_meta_bin', 'lymph_meta_bin',
    'ascites_bin', 'varices_bin',
    'albi_grade_num', 'tbil_std', 'alb_std', 'plt_std',
    'age_std', 'tumor_size_std', 'nlr_std',
]


# ══════════════════════════════════════════════════════════════════════
# 辅助函数
# ══════════════════════════════════════════════════════════════════════

def build_psm_covariates(df):
    """
    构建 PSM 协变量（与 01_propensity_score_matching.R 逻辑一致）
    返回 df，增加了 20 个 PSM 列
    """
    d = df.copy()

    # 分类变量
    d['afp_cat'] = pd.cut(d['afp'], bins=[-np.inf, 20, 400, np.inf],
                          labels=[0, 1, 2]).astype(float)
    d['pivka_cat'] = pd.cut(d['pivka'], bins=[-np.inf, 40, 400, np.inf],
                            labels=[0, 1, 2]).astype(float)
    d['pvtt_grade_cat'] = d['pvtt_classification'].map({
        'Absent': 0, 'Vp1/2': 1, 'Vp3/4': 2
    }).fillna(0).astype(float)

    # 二分类变量
    d['tumor_gt10cm']    = (d['tumor_max_diameter_cm'] > 10).astype(float)
    d['tumor_multiple']  = (d['tumor_count_category'] == '>3').astype(float)
    d['pvtt_present']    = (d['pvtt_classification'] != 'Absent').astype(float)
    d['hvtt_present']    = (d['hvtt'] == 'Yes').astype(float)
    d['ivc_ra_present']  = (d['ivc_or_ra_thrombus'] == 'Yes').astype(float)
    d['distant_meta_bin']= (d['distant_metastasis'] == 'Yes').astype(float)
    d['lymph_meta_bin']  = (d['lymph_node_metastasis'] == 'Yes').astype(float)
    d['ascites_bin']     = (d['ascites'] != 'Absent').astype(float)
    d['varices_bin']     = (d['varices'] == 'Yes').astype(float)
    d['albi_grade_num']  = pd.to_numeric(d['albi_grade'], errors='coerce')

    # 连续变量（log + standardize）
    d['pivka_log']      = np.log10(d['pivka'].clip(lower=0.01) + 1)
    d['tbil_log']       = np.log10(d['tbil'].clip(lower=0.01) + 1)

    # 标准化（在全量数据上 fit）
    for col, src in [
        ('pivka_std',      'pivka_log'),
        ('tbil_std',       'tbil_log'),
        ('alb_std',        'alb'),
        ('plt_std',        'plt'),
        ('nlr_std',        'nlr'),
        ('age_std',        'age'),
        ('tumor_size_std', 'tumor_max_diameter_cm'),
    ]:
        vals = pd.to_numeric(d[src], errors='coerce')
        mean, std = vals.mean(), vals.std()
        if std > 0:
            d[col] = (vals - mean) / std
        else:
            d[col] = 0.0

    return d


def compute_iptw(df, group_col, group_order):
    """
    多分类 IPTW：
      - multinomial logistic 回归 → P(group=k | X)
      - 权重 w_i = 1 / P(group=actual_group_i | X)
    返回 df 增加 'iptw' 列，以及模型对象
    """
    valid_groups = [g for g in group_order if (df[group_col] == g).any()]
    sub = df[df[group_col].isin(valid_groups)].copy()

    # 准备特征矩阵
    X = sub[PSM_COVARIATE_NAMES].values
    # 填充 NaN 为 0
    X = np.nan_to_num(X, nan=0.0)
    y = sub[group_col].map({g: i for i, g in enumerate(valid_groups)}).values

    # Multinomial logistic regression
    lr = LogisticRegression(
        solver='lbfgs',
        max_iter=1000,
        C=1.0,
    )
    lr.fit(X, y)

    # 预测概率
    probs = lr.predict_proba(X)  # shape (n, n_classes)

    # IPTW: w_i = 1 / P(group=actual)
    iptw = np.array([1.0 / max(probs[i, y[i]], 1e-6) for i in range(len(y))])

    # 权重稳定化：w_i = P(group=actual) / P(group=actual|X) ≈ n_k/N / ps_k
    # 使用标准化权重（乘以 n/N）
    class_freq = np.bincount(y) / len(y)
    iptw_stab = np.array([
        class_freq[y[i]] / max(probs[i, y[i]], 1e-6) for i in range(len(y))
    ])

    sub = sub.copy()
    sub['iptw_raw'] = iptw
    sub['iptw'] = iptw_stab

    print(f'    多分类 LR: {len(valid_groups)} 组, 样本量={len(sub)}')
    print(f'    权重统计: mean={iptw_stab.mean():.3f}, '
          f'std={iptw_stab.std():.3f}, '
          f'min={iptw_stab.min():.3f}, max={iptw_stab.max():.3f}')

    return sub, lr, valid_groups


def weighted_logrank_test(df, group_col, valid_groups, weights='iptw'):
    """
    加权 log-rank 检验 — 通过加权 Cox 回归的 Wald 整体检验实现
    H0: 所有组别系数 = 0（即组间无差异）
    """
    try:
        from lifelines import CoxPHFitter
        sub = df[[group_col, 'os_months', 'event', weights]].dropna().copy()
        sub = sub[np.isfinite(sub[weights])]

        # 确保数值类型
        sub['os_months'] = sub['os_months'].astype(float)
        sub['event'] = sub['event'].astype(int)
        sub[weights] = sub[weights].astype(float)

        # 创建哑变量，使用安全列名
        ref = valid_groups[0]
        for idx, g in enumerate(valid_groups[1:]):
            sub[f'd{idx}'] = (sub[group_col] == g).astype(int)

        dummy_cols = [f'd{idx}' for idx in range(len(valid_groups) - 1)]
        if not dummy_cols:
            return np.nan

        # 只保留 Cox 需要的列
        fit_cols = ['os_months', 'event', weights] + dummy_cols
        sub_fit = sub[fit_cols].copy()

        # 加权 Cox，robust SE
        cph = CoxPHFitter()
        cph.fit(
            sub_fit,
            duration_col='os_months',
            event_col='event',
            weights_col=weights,
            robust=True,
        )

        # 整体 Wald 检验
        summary = cph.summary
        z_vals = summary.loc[dummy_cols, 'z'].values
        wald_chi2 = np.sum(z_vals ** 2)
        from scipy import stats
        p_val = 1 - stats.chi2.cdf(wald_chi2, df=len(dummy_cols))
        return p_val
    except Exception as e:
        print(f'    [加权检验失败] {e}')
        return np.nan


def compute_smd(df, group_col, valid_groups, weights=None):
    """
    计算各协变量在各组间的标准化均值差 (SMD)
    若 weights 不为 None，计算加权 SMD
    """
    results = []
    n_groups = len(valid_groups)

    for cov in PSM_COVARIATE_NAMES:
        for i in range(n_groups):
            for j in range(i + 1, n_groups):
                g1, g2 = valid_groups[i], valid_groups[j]
                v1 = df.loc[df[group_col] == g1, cov].values
                v2 = df.loc[df[group_col] == g2, cov].values
                v1 = np.nan_to_num(v1, nan=0.0).astype(float)
                v2 = np.nan_to_num(v2, nan=0.0).astype(float)

                if weights is not None:
                    w1 = df.loc[df[group_col] == g1, weights].values
                    w2 = df.loc[df[group_col] == g2, weights].values
                    w1 = np.nan_to_num(w1, nan=0.0)
                    w2 = np.nan_to_num(w2, nan=0.0)
                    # 加权均值和标准差
                    m1 = np.average(v1, weights=w1)
                    m2 = np.average(v2, weights=w2)
                    # 加权 pooled std
                    w_all = np.concatenate([w1, w2])
                    v_all = np.concatenate([v1, v2])
                    m_all = np.average(v_all, weights=w_all)
                    var1 = np.average((v1 - m1)**2, weights=w1)
                    var2 = np.average((v2 - m2)**2, weights=w2)
                    pooled_std = np.sqrt((var1 * (w1.sum() - 1) + var2 * (w2.sum() - 1)) /
                                         max(w1.sum() + w2.sum() - 2, 1))
                else:
                    m1, m2 = np.mean(v1), np.mean(v2)
                    pooled_std = np.sqrt((np.var(v1, ddof=1) + np.var(v2, ddof=1)) / 2)

                smd = abs(m1 - m2) / max(pooled_std, 1e-8)
                results.append({
                    'covariate': cov,
                    'group1': g1,
                    'group2': g2,
                    'smd': round(smd, 4),
                    'weighted': weights is not None,
                })
    return pd.DataFrame(results)


def draw_weighted_km(df, group_col, group_order, color_map, label_map,
                     title, filename, style_map=None, xlim=36, use_weights=True):
    """加权 KM 绘图：使用 KaplanMeierFitter + 权重"""
    valid_groups = [g for g in group_order if (df[group_col] == g).any()]
    weight_col = 'iptw' if use_weights else None

    groups_data = []
    for g in valid_groups:
        sub = df[df[group_col] == g].dropna(subset=['os_months']).copy()
        if len(sub) == 0:
            continue

        w = sub[weight_col].values if weight_col else np.ones(len(sub))
        w = np.nan_to_num(w, nan=0.0)
        w = np.clip(w, 0, np.percentile(w, 99))  # 截断极端权重

        kmf = KaplanMeierFitter()
        kmf.fit(sub['os_months'], event_observed=sub['event'],
                weights=w, label=g)
        groups_data.append({
            'kmf': kmf, 'name': g,
            'color': color_map[g], 'label': label_map.get(g, g),
            'ls': (style_map or {}).get(g, '-'),
            'n_eff': w.sum(),  # 有效样本量
            'n_raw': len(sub),
        })

    n_groups = len(groups_data)
    fig, (ax_km, ax_risk) = plt.subplots(
        2, 1, figsize=(8, 6.5),
        gridspec_kw={'height_ratios': [3.5, 1], 'hspace': 0.08},
    )

    # ── 生存曲线 ──
    for gd in groups_data:
        kmf   = gd['kmf']
        color = gd['color']
        n_eff = gd['n_eff']
        n_raw = gd['n_raw']
        t     = kmf.survival_function_.index.values
        s     = kmf.survival_function_.iloc[:, 0].values
        ci_lo = kmf.confidence_interval_.iloc[:, 0].values
        ci_hi = kmf.confidence_interval_.iloc[:, 1].values

        label_str = f'{gd["label"]} (n={n_raw:,})'
        ax_km.step(t, s, where='post', color=color, linewidth=1.8,
                   linestyle=gd['ls'], label=label_str, zorder=3)
        # 七条曲线各带一条置信带时，0.08 的叠加会糊成一片灰、把曲线本身吃掉；
        # 压到 0.05 并显式压在曲线之下，只留"有多不确定"的观感。
        ax_km.fill_between(t, ci_lo, ci_hi, step='post', alpha=0.05,
                           color=color, linewidth=0, zorder=1)

    ax_km.set_xlim(0, xlim)
    ax_km.set_ylim(-0.02, 1.05)
    ax_km.set_ylabel('Overall Survival Probability')
    ax_km.set_title(title, fontweight='bold', pad=8)
    ax_km.set_xticks(RISK_TIMES)
    ax_km.yaxis.set_major_locator(mticker.MultipleLocator(0.2))
    ax_km.legend(loc='lower left', handlelength=2.0, fontsize=8)
    ax_km.axhline(y=0.5, color='#DDDDDD', linewidth=0.5, linestyle='--', zorder=0)

    # ── Number at Risk（原始人数） ──
    ax_risk.set_xlim(0, xlim + 0.5)
    ax_risk.set_ylim(-0.8, n_groups + 0.2)
    ax_risk.axis('off')
    ax_risk.text(xlim / 2, n_groups - 0.1, 'No. at risk',
                 ha='center', va='top', fontsize=9,
                 color='#666666', style='italic')
    for i, gd in enumerate(groups_data):
        y   = n_groups - i - 0.9
        kmf = gd['kmf']
        for t_pt in RISK_TIMES:
            idx = kmf.event_table.index[kmf.event_table.index <= t_pt]
            n   = int(kmf.event_table.loc[idx[-1], 'at_risk']) if len(idx) else 0
            ax_risk.text(t_pt, y, str(n), ha='center', va='center',
                         fontsize=8, color=gd['color'], fontweight='bold')
    ax_risk.text(xlim / 2, -0.65, 'Time (months)',
                 ha='center', va='center', fontsize=11, color='#333333')

    # ── P 值 ──
    if use_weights:
        p_val = weighted_logrank_test(df, group_col, valid_groups)
    else:
        sub_valid = df[df[group_col].isin(valid_groups)]
        result = multivariate_logrank_test(
            sub_valid['os_months'], sub_valid[group_col], sub_valid['event']
        )
        p_val = result.p_value

    weight_label = 'IPTW-weighted ' if use_weights else ''
    p_fmt = 'P < 0.001' if p_val < 0.001 else f'P = {p_val:.3f}'
    ax_km.text(0.97, 0.97, f'{weight_label}{p_fmt}',
               transform=ax_km.transAxes, fontsize=9, va='top', ha='right',
               bbox=STATS_BOX, fontweight='bold')

    # ── 保存 ──
    fig.savefig(os.path.join(FIG_DIR, f'{filename}.pdf'),
                bbox_inches='tight', pad_inches=0.05)
    fig.savefig(os.path.join(FIG_DIR, f'{filename}.png'),
                dpi=300, bbox_inches='tight', pad_inches=0.05)
    plt.close(fig)
    print(f'  ✓ {filename}.pdf/.png  (P = {p_val:.4f})')
    return p_val


# ══════════════════════════════════════════════════════════════════════
# 主流程
# ══════════════════════════════════════════════════════════════════════

print('1. 读取数据...')

# 读取完整 analysis_ready（需要 PSM 变量）
df_ar = pd.read_csv(os.path.join(DATA_DIR, 'analysis_ready.csv'))
df_path = pd.read_csv(os.path.join(PATH_DIR, 'haic_alone_treatment_paths_per_patient.csv'),
                      usecols=['patient_id', 'path_collapsed'])

# 筛选 HAIC_alone 组
df = df_ar[df_ar['main_group'] == 'HAIC_alone'].copy()
df = df.merge(df_path, on='patient_id', how='left')

# 2026-09-11：一线 HAIC 队列中不应出现 TACE 先于首次 HAIC 的路径；
# 剔除 path_collapsed 中 TACE 位于首个 HAIC 之前的患者（TACE-HAIC、RESECTION-TACE-HAIC 等）。
def _tace_before_first_haic(p):
    toks = str(p).split('-')
    pre = toks[:toks.index('HAIC')] if 'HAIC' in toks else toks
    return any('TACE' in t for t in pre)
_excl = df['path_collapsed'].apply(_tace_before_first_haic)
print(f'   剔除 TACE 先于首次 HAIC 的患者: {int(_excl.sum())} 例 '
      f'({df.loc[_excl, "path_collapsed"].value_counts().to_dict()})')
df = df[~_excl].copy()

# 清洗
df = df[df['os_months'] >= 0].copy()
df['event'] = df['death_status'].map(
    {'Yes': 1, 'No': 0, '1': 1, '0': 0, 1: 1, 0: 0}
).fillna(0).astype(int)
df['os_months'] = df['os_months'].astype(float)

print(f'   HAIC_alone 总人数: {len(df)}')

# 构建 PSM 协变量
print('\n2. 构建 PSM 协变量（20 个，与 step3 一致）...')
df = build_psm_covariates(df)
print(f'   协变量构建完成: {len(PSM_COVARIATE_NAMES)} 个')

# ── 构建分组变量 ──────────────────────────────────────────────────────

# 图1: collapsed path (Top-6 + Other)
top6_paths = ['HAIC', 'HAIC-RESECTION', 'HAIC-ABLATION',
              'HAIC-RESECTION-ABLATION', 'HAIC-TACE']
df['collapsed_group'] = df['path_collapsed'].apply(
    lambda x: x if x in top6_paths else 'Other'
)
df['collapsed_group'] = pd.Categorical(df['collapsed_group'],
                                        categories=COLLAPSED_ORDER, ordered=True)

# 图2: 4 组合并分类
local_curative = ['HAIC-RESECTION', 'HAIC-ABLATION', 'HAIC-RESECTION-ABLATION']

def categorize_path(p):
    if p == 'HAIC':
        return 'HAIC only'
    elif p in local_curative:
        return 'HAIC + Local curative'
    elif 'TACE' in p or 'HAIC_TACE' in p:
        return 'HAIC → TACE'
    else:
        return 'Other paths'

df['category_group'] = df['path_collapsed'].apply(categorize_path)
df['category_group'] = pd.Categorical(df['category_group'],
                                       categories=CATEGORY_ORDER, ordered=True)

# 打印分组人数
print('\n── 图1 分组 (path_collapsed) ──')
for g in COLLAPSED_ORDER:
    n = (df['collapsed_group'] == g).sum()
    print(f'  {g:40s}  n={n}')

print('\n── 图2 分组 (4 组合并) ──')
for g in CATEGORY_ORDER:
    n = (df['category_group'] == g).sum()
    print(f'  {g:30s}  n={n}')


# ══════════════════════════════════════════════════════════════════════
# IPTW 计算
# ══════════════════════════════════════════════════════════════════════

print('\n3. 计算 IPTW...')

# 图1: collapsed path IPTW
print('\n  ── 图1 (collapsed path) ──')
df_c, lr_c, vg_c = compute_iptw(df, 'collapsed_group', COLLAPSED_ORDER)

# 图2: category IPTW
print('\n  ── 图2 (4 组合并) ──')
df_k, lr_k, vg_k = compute_iptw(df, 'category_group', CATEGORY_ORDER)


# ══════════════════════════════════════════════════════════════════════
# SMD 平衡检验
# ══════════════════════════════════════════════════════════════════════

print('\n4. 计算加权前后 SMD...')

# 图1
smd_crude_c = compute_smd(df_c, 'collapsed_group', vg_c, weights=None)
smd_iptw_c  = compute_smd(df_c, 'collapsed_group', vg_c, weights='iptw')
smd_c = pd.concat([smd_crude_c, smd_iptw_c]).reset_index(drop=True)
smd_c.to_csv(os.path.join(RES_DIR, 'iptw_balance_collapsed.csv'), index=False)

max_smd_crude = smd_crude_c['smd'].max()
max_smd_iptw  = smd_iptw_c['smd'].max()
print(f'  Collapsed: max SMD crude={max_smd_crude:.4f}, IPTW={max_smd_iptw:.4f}')

# 图2
smd_crude_k = compute_smd(df_k, 'category_group', vg_k, weights=None)
smd_iptw_k  = compute_smd(df_k, 'category_group', vg_k, weights='iptw')
smd_k = pd.concat([smd_crude_k, smd_iptw_k]).reset_index(drop=True)
smd_k.to_csv(os.path.join(RES_DIR, 'iptw_balance_category.csv'), index=False)

max_smd_crude_k = smd_crude_k['smd'].max()
max_smd_iptw_k  = smd_iptw_k['smd'].max()
print(f'  Category:  max SMD crude={max_smd_crude_k:.4f}, IPTW={max_smd_iptw_k:.4f}')


# ══════════════════════════════════════════════════════════════════════
# 绘制 KM 曲线
# ══════════════════════════════════════════════════════════════════════

print('\n5. 绘制 KM 曲线...')

# ── 图1: 按 collapsed path ──
print('\n  图1a: IPTW 加权...')
draw_weighted_km(
    df=df_c, group_col='collapsed_group', group_order=COLLAPSED_ORDER,
    color_map=COLLAPSED_COLORS, label_map=COLLAPSED_LABELS,
    style_map=COLLAPSED_STYLES,
    title='HAIC Alone — KM by Treatment Path (IPTW-weighted)',
    filename='km_iptw_by_collapsed_path',
    use_weights=True,
)

print('\n  图1b: 未加权对照...')
draw_weighted_km(
    df=df_c, group_col='collapsed_group', group_order=COLLAPSED_ORDER,
    color_map=COLLAPSED_COLORS, label_map=COLLAPSED_LABELS,
    style_map=COLLAPSED_STYLES,
    title='HAIC Alone — KM by Treatment Path (Unweighted)',
    filename='km_iptw_by_collapsed_path_crude',
    use_weights=False,
)

# ── 图2: 按 4 组合并分类 ──
print('\n  图2a: IPTW 加权...')
draw_weighted_km(
    df=df_k, group_col='category_group', group_order=CATEGORY_ORDER,
    color_map=CATEGORY_COLORS, label_map={g: g for g in CATEGORY_ORDER},
    style_map=CATEGORY_STYLES,
    title='HAIC Alone — KM by Treatment Category (IPTW-weighted)',
    filename='km_iptw_by_path_category',
    use_weights=True,
)

print('\n  图2b: 未加权对照...')
draw_weighted_km(
    df=df_k, group_col='category_group', group_order=CATEGORY_ORDER,
    color_map=CATEGORY_COLORS, label_map={g: g for g in CATEGORY_ORDER},
    style_map=CATEGORY_STYLES,
    title='HAIC Alone — KM by Treatment Category (Unweighted)',
    filename='km_iptw_by_path_category_crude',
    use_weights=False,
)

print(f'\n完成！输出目录: {FIG_DIR}')
print(f'       SMD 表:   {RES_DIR}')
