#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
亚组分析可视化 — 发表级森林图 + KM 曲线
读取 R 端 OW 分析结果，绘制 Nature/Lancet 级图表
支持两组对比: I (HAIC+I) 和 IT (HAIC+I+T)
"""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
import os
import sys
import math
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
from palette import ARM_COLORS
from group_names import GROUP_SHORT
# 亚组图 2x2 迷你 KM 面板图例 fontsize=8，空间紧张，用简写（见 GROUP_SHORT）。

BASE_DIR = WORKSPACE   # data/, results/, figures/ live under the workspace
RES_DIR  = os.path.join(BASE_DIR, 'results', 'subgroup_analysis')
FIG_DIR  = os.path.join(BASE_DIR, 'figures', 'subgroup')
DATA_DIR = os.path.join(BASE_DIR, 'data')
os.makedirs(FIG_DIR, exist_ok=True)

# ════════════════════════════════════════════════════════════════
# 全局 rcParams — 发表级规范
# ════════════════════════════════════════════════════════════════
plt.rcParams.update({
    'font.family':        'sans-serif',
    'font.sans-serif':    ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size':           8,
    'axes.labelsize':      9,
    'axes.titlesize':     10,
    'xtick.labelsize':     7,
    'ytick.labelsize':     7,
    'legend.fontsize':     7,
    'axes.linewidth':      0.6,
    'axes.spines.top':     False,
    'axes.spines.right':   False,
    'xtick.major.width':   0.6,
    'ytick.major.width':   0.6,
    'xtick.major.size':    3.0,
    'ytick.major.size':    3.0,
    'lines.linewidth':     1.5,
    'lines.markersize':    4,
    'legend.frameon':      False,
    'legend.borderpad':    0.3,
    'legend.handlelength': 1.5,
    'figure.dpi':         150,
    'savefig.dpi':        300,
    'savefig.bbox':       'tight',
    'savefig.pad_inches':  0.05,
    'pdf.fonttype':        42,
    'ps.fonttype':         42,
    'axes.grid':           False,
})

# 等效区标注色：纯中性灰阶，不编码分组/显著性（分组色一律走 palette 的 ARM_COLORS）。
COL_EQUIV = '#999999'

# --- 对比组配置 ---
COMPARISONS = [
    {
        'tag': 'I',
        'treat_group': 'HAIC+I_concurrent',
        'control_group': 'HAIC_then_I',
        'treat_label': GROUP_SHORT['HAIC+I_concurrent'],
        'control_label': GROUP_SHORT['HAIC_then_I'],
        'title_short': 'HAIC+ICI Concurrent vs Delayed',
    },
    {
        'tag': 'IT',
        'treat_group': 'HAIC+I+T_concurrent',
        'control_group': 'HAIC_then_I+T',
        'treat_label': GROUP_SHORT['HAIC+I+T_concurrent'],
        'control_label': GROUP_SHORT['HAIC_then_I+T'],
        'title_short': 'HAIC+ICI+TKI Concurrent vs Delayed',
    },
]

for COMP in COMPARISONS:
    CMP_TAG       = COMP['tag']
    TREAT_GROUP   = COMP['treat_group']
    CONTROL_GROUP = COMP['control_group']
    TREAT_LABEL   = COMP['treat_label']
    CTRL_LABEL    = COMP['control_label']
    TITLE_SHORT   = COMP['title_short']

    CMP_RES_DIR = os.path.join(RES_DIR, CMP_TAG)
    CMP_FIG_DIR = os.path.join(FIG_DIR, CMP_TAG)
    os.makedirs(CMP_FIG_DIR, exist_ok=True)

    print(f'\n{"#"*70}')
    print(f'#  对比组: {TREAT_GROUP} vs {CONTROL_GROUP}  (tag={CMP_TAG})')
    print(f'{"#"*70}')

    # ════════════════════════════════════════════════════════════════
    # 1. 读取数据
    # ════════════════════════════════════════════════════════════════
    print('1. 读取 OW 分析结果...')
    df_ow    = pd.read_csv(os.path.join(CMP_RES_DIR, f'ow_subgroup_results_{CMP_TAG}.csv'))
    df_inter = pd.read_csv(os.path.join(CMP_RES_DIR, f'ow_interaction_tests_{CMP_TAG}.csv'))

    df_all = pd.read_csv(os.path.join(DATA_DIR, 'analysis_ready.csv'))
    df_all = df_all[df_all['os_months'] >= 0].copy()
    df_pop = df_all[df_all['main_group'].isin([TREAT_GROUP, CONTROL_GROUP])].copy()
    df_pop['event'] = df_pop['death_status'].map(
        {'Yes': 1, 'No': 0, '1': 1, '0': 0, 1: 1, 0: 0}).fillna(0).astype(int)
    df_pop['treat'] = (df_pop['main_group'] == TREAT_GROUP).astype(int)

    cph_all = CoxPHFitter()
    cph_all.fit(df_pop[['os_months', 'event', 'treat']],
                duration_col='os_months', event_col='event')
    hr_all = float(np.exp(cph_all.params_['treat']))
    ci_all = np.exp(cph_all.confidence_intervals_.loc['treat']).values
    p_all  = float(cph_all.summary.loc['treat', 'p'])
    n_conc = int(df_pop['treat'].sum())
    n_then = int((df_pop['treat'] == 0).sum())

    # PSM results — try to load (may not exist for all comparisons)
    has_psm = False
    try:
        psm_csv = os.path.join(PSM_MATCHED_IDS_DIR, 'survival_analysis_final.csv')
        df_psm  = pd.read_csv(psm_csv)
        psm_rows = df_psm[(df_psm['Group1'] == TREAT_GROUP) &
                          (df_psm['Group2'] == CONTROL_GROUP)]
        if len(psm_rows) > 0:
            row_psm = psm_rows.iloc[0]
            hr_psm    = 1.0 / float(row_psm['HR'])
            ci_psm_lo = 1.0 / float(row_psm['CI_upper'])
            ci_psm_hi = 1.0 / float(row_psm['CI_lower'])
            p_psm     = float(row_psm['P_value'])
            n_psm     = int(row_psm['N1_after']) + int(row_psm['N2_after'])
            has_psm = True
    except Exception:
        pass

    print(f'   Overall unadjusted: HR={hr_all:.3f} ({ci_all[0]:.3f}-{ci_all[1]:.3f}) P={p_all:.4f}')
    if has_psm:
        print(f'   Overall PSM:        HR={hr_psm:.3f} ({ci_psm_lo:.3f}-{ci_psm_hi:.3f}) P={p_psm:.4f}')
    else:
        print(f'   Overall PSM:        N/A (no PSM results for this comparison)')

    # ════════════════════════════════════════════════════════════════
    # 2. 发表级森林图
    # ════════════════════════════════════════════════════════════════
    print('\n2. 绘制发表级森林图...')

    overall_csv = os.path.join(CMP_RES_DIR, f'ow_overall_results_{CMP_TAG}.csv')
    if not os.path.exists(overall_csv):
        raise SystemExit(f'FAIL: 缺 {overall_csv}（应由 01_subgroup_overlap_weighting.R 产出）')
    ov = pd.read_csv(overall_csv).iloc[0]

    ROWS = [
        # (label, csv_key, row_type)
        # row_type: 'overall_ow', 'sep', 'header', 'section_hdr', 'sub', 'sub_comp'
        ('Overall (overlap weighted)', '__overall_ow__', 'overall_ow'),
        ('SEP',                     '__sep1__',     'sep'),
        ('Composite high-risk',     'Composite high-risk', 'header'),
        ('SEP',                     '__sep2__',     'sep'),
        ('Distant metastasis',      '__hdr_dm__',   'section_hdr'),
        ('  Yes',                   'Distant metastasis',        'sub'),
        ('  No',                    'Non-Distant metastasis',    'sub_comp'),
        ('Tumor count',             '__hdr_tc__',   'section_hdr'),
        ('  >3',                    'Tumor count >3',            'sub'),
        ('  \u22643',               'Non-Tumor count >3',        'sub_comp'),
        ('ALBI grade',              '__hdr_albi__', 'section_hdr'),
        ('  2\u20133',              'ALBI grade 2-3',            'sub'),
        ('  1',                     'Non-ALBI grade 2-3',        'sub_comp'),
    ]

    EQUIV_LO, EQUIV_HI = 0.60, 1.67

    COLOR_MAP = {
        'overall_ow':  ARM_COLORS['deferred'],
        'header':      ARM_COLORS['deferred'],
        'sub':         ARM_COLORS['deferred'],
        'sub_comp':    ARM_COLORS['deferred'],
    }

    ROW_H       = 0.42
    SEP_H       = 0.15
    SECTION_H   = 0.30
    FIG_W       = 7.2

    y_positions = []
    y = 0
    for r in ROWS:
        rtype = r[2]
        if rtype == 'sep':
            y -= SEP_H
            y_positions.append(y)
        elif rtype == 'section_hdr':
            y -= SECTION_H
            y_positions.append(y)
        else:
            y -= ROW_H
            y_positions.append(y)

    y_min = min(y_positions) - ROW_H * 0.6
    y_max = 0 + ROW_H * 0.3

    fig_h = (y_max - y_min) / 2.54 * 2.54 * 0.38
    fig_h = max(fig_h, 5.5)
    fig_h = min(fig_h, 7.5)

    fig, ax = plt.subplots(figsize=(FIG_W, 6.2))

    # 左端留出专用标签带：原 X_MIN=0.20 时 "Overall (PSM matched) (n=204)" 一类长标签
    # 会横向压进置信区间区域。对数轴下把左界外推一个量级，使 HR=1.0 落在约 64% 宽度处，
    # 左侧约 55% 空出给标签。刻度仍固定在 0.3–5.0，数据区外观不变。
    X_MIN, X_MAX = 0.035, 6.5
    ax.set_xlim(X_MIN, X_MAX)
    ax.set_xscale('log')
    ax.set_ylim(y_min, y_max)
    ax.set_yticks([])
    ax.spines['left'].set_visible(False)

    ax.axvline(x=1.0, color='#555555', linestyle='--', linewidth=0.8, alpha=0.6, zorder=1)

    ax.axvspan(EQUIV_LO, EQUIV_HI, alpha=0.04, color=COL_EQUIV, zorder=0)
    ax.axvline(x=EQUIV_LO, color=COL_EQUIV, linestyle=':', linewidth=0.5, alpha=0.4, zorder=1)
    ax.axvline(x=EQUIV_HI, color=COL_EQUIV, linestyle=':', linewidth=0.5, alpha=0.4, zorder=1)

    HEADER_Y = y_max - ROW_H * 0.05
    COL_LABEL = 0.01
    # 右侧三列按「轴分数」定位，与 X_MIN 解耦。原写法 X_MAX*常数 是数据坐标，
    # 一旦改动 X_MIN（对数跨度变化），轴外偏移映射到的实际宽度就会被压缩，HR 列与 P 列相撞。
    _span = math.log10(X_MAX / X_MIN)
    _at = lambda frac: X_MIN * 10 ** (frac * _span)
    COL_HR    = _at(1.040)
    COL_P     = _at(1.334)
    COL_PINT  = _at(1.490)

    ax.text(COL_LABEL, HEADER_Y, 'Subgroup', ha='left', va='bottom',
            fontsize=8.5, fontweight='bold', color='#111111',
            transform=ax.get_yaxis_transform())
    ax.text(COL_HR, HEADER_Y, 'HR (95% CI)', ha='left', va='bottom',
            fontsize=7.5, fontweight='bold', color='#111111')
    ax.text(COL_P, HEADER_Y, 'P', ha='center', va='bottom',
            fontsize=7.5, fontweight='bold', color='#111111')
    ax.text(COL_PINT, HEADER_Y, 'P int', ha='center', va='bottom',
            fontsize=7.5, fontweight='bold', color='#111111')

    ax.axhline(y=HEADER_Y - 0.06, color='#333333', linewidth=0.8,
               xmin=0, xmax=1, clip_on=False)

    def fmt_p(p):
        if p < 0.001:
            return '<0.001'
        return f'{p:.3f}'

    for idx, (label, key, rtype) in enumerate(ROWS):
        ypos = y_positions[idx]

        if rtype == 'sep':
            ax.axhline(y=ypos + SEP_H * 0.5, color='#E0E0E0', linewidth=0.4,
                       xmin=0, xmax=1, clip_on=False)
            continue

        if rtype == 'section_hdr':
            ax.text(COL_LABEL, ypos, label, ha='left', va='center',
                    fontsize=8, fontweight='bold', fontstyle='italic', color='#333333',
                    transform=ax.get_yaxis_transform())
            continue

        if rtype == 'overall_ow':
            hr, ci_lo, ci_hi, p_val = float(ov['HR_OW']), float(ov['CI95_lo_OW']), float(ov['CI95_hi_OW']), float(ov['P_OW'])
            n_total = int(ov['N_deferred']) + int(ov['N_concurrent'])
            p_int_str = ''
        else:
            row = df_ow[df_ow['Subgroup'] == key]
            if row.empty:
                continue
            row = row.iloc[0]
            hr      = float(row['HR_OW'])
            ci_lo   = float(row['CI95_lo_OW'])
            ci_hi   = float(row['CI95_hi_OW'])
            p_val   = float(row['P_OW'])
            n_total = int(row['N_deferred']) + int(row['N_concurrent'])

            inter_row = df_inter[df_inter['Subgroup'] == key]
            if not inter_row.empty:
                p_int_str = fmt_p(float(inter_row.iloc[0]['P_interaction']))
            else:
                base_name = key.replace('Non-', '')
                inter_row2 = df_inter[df_inter['Subgroup'] == base_name]
                p_int_str = ''

        color = COLOR_MAP.get(rtype, ARM_COLORS['deferred'])
        is_sig = p_val < 0.05
        dot_color = color

        lbl_weight = 'bold' if rtype in ('overall_ow', 'header') else 'normal'
        lbl_size   = 8.5 if rtype in ('overall_ow', 'header') else 7.5
        lbl_x      = COL_LABEL if rtype in ('overall_ow', 'header') else 0.04

        display_label = f'{label}  (n={n_total})'
        ax.text(lbl_x, ypos, display_label, ha='left', va='center',
                fontsize=lbl_size, fontweight=lbl_weight, color='#111111',
                transform=ax.get_yaxis_transform())

        ci_lo_plot = max(ci_lo, X_MIN * 1.02)
        ci_hi_plot = min(ci_hi, X_MAX * 0.98)

        ax.plot([ci_lo_plot, ci_hi_plot], [ypos, ypos],
                color=dot_color, linewidth=1.6, solid_capstyle='round', zorder=3)
        for xc in [ci_lo_plot, ci_hi_plot]:
            ax.plot([xc, xc], [ypos - ROW_H * 0.10, ypos + ROW_H * 0.10],
                    color=dot_color, linewidth=0.9, zorder=3)

        d_size = 55 if rtype in ('overall_ow', 'header') else 38
        ax.scatter([hr], [ypos], marker='D', s=d_size,
                   color=dot_color, zorder=4, linewidths=0)

        hr_txt = f'{hr:.2f} ({ci_lo:.2f}\u2013{ci_hi:.2f})'
        txt_color = '#333333'
        ax.text(COL_HR, ypos, hr_txt, ha='left', va='center',
                fontsize=7, color=txt_color,
                fontweight='bold' if is_sig else 'normal', fontfamily='monospace')
        ax.text(COL_P, ypos, fmt_p(p_val), ha='center', va='center',
                fontsize=7, color=txt_color, fontweight='bold' if is_sig else 'normal')
        if p_int_str:
            ax.text(COL_PINT, ypos, p_int_str, ha='center', va='center',
                    fontsize=7, color='#555555')

    ax.axhline(y=y_min + ROW_H * 0.3, color='#333333', linewidth=0.8,
               xmin=0, xmax=1, clip_on=False)

    ax.set_xlabel('Hazard Ratio (95% CI)', fontsize=9, labelpad=8)
    xticks = [0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0]
    ax.set_xticks(xticks)
    ax.set_xticklabels([str(x) for x in xticks], fontsize=7.5)

    _fav_kw = dict(va='top', fontsize=7.5, color='#555555', transform=ax.get_xaxis_transform())
    ax.text(0.30, -0.14, '\u2190 Favors deferred', ha='left', **_fav_kw)
    ax.text(5.00, -0.14, 'Favors concurrent \u2192', ha='right', **_fav_kw)

    legend_elements = [
        mlines.Line2D([0], [0], color=ARM_COLORS['deferred'], linewidth=1.5,
                      marker='D', markersize=4.5, markerfacecolor=ARM_COLORS['deferred'],
                      label='Overlap weighted'),
        mpatches.Patch(facecolor=COL_EQUIV, alpha=0.12, edgecolor=COL_EQUIV,
                       linewidth=0.5, label='Equivalence [0.60\u20131.67]'),
    ]
    ax.legend(handles=legend_elements, loc='lower center',
              bbox_to_anchor=(0.42, -0.20), ncol=2,
              fontsize=6.5, frameon=False, handlelength=1.8,
              columnspacing=0.8, handletextpad=0.4)

    plt.tight_layout()
    out_forest = os.path.join(CMP_FIG_DIR, f'ow_subgroup_forest_plot_{CMP_TAG}')
    fig.savefig(f'{out_forest}.pdf', bbox_inches='tight', pad_inches=0.08)
    fig.savefig(f'{out_forest}.png', dpi=300, bbox_inches='tight', pad_inches=0.08)
    plt.close(fig)
    print(f'   森林图已保存: {out_forest}.pdf/.png')

    # ════════════════════════════════════════════════════════════════
    # 3. 发表级 KM 曲线 (2×2 多面板 + 风险表)
    # ════════════════════════════════════════════════════════════════
    print('\n3. 绘制发表级 KM 曲线...')

    plt.rcParams.update({
        'font.size':          10,
        'axes.labelsize':     11,
        'axes.titlesize':     12,
        'xtick.labelsize':     9,
        'ytick.labelsize':     9,
        'legend.fontsize':     9,
        'axes.linewidth':      0.8,
        'xtick.major.width':   0.8,
        'ytick.major.width':   0.8,
        'xtick.major.size':    3.5,
        'ytick.major.size':    3.5,
        'lines.linewidth':     2.0,
    })

    RISK_TIMES = [0, 6, 12, 18, 24, 30, 36]
    STATS_BOX  = dict(boxstyle='round,pad=0.4', facecolor='white',
                      edgecolor='#CCCCCC', alpha=0.95, linewidth=0.5)

    KM_SUBGROUPS = [
        ('Composite high-risk', 'Composite_high-risk'),
        ('Distant metastasis',  'Distant_metastasis'),
        ('Tumor count >3',      'Tumor_count__3'),
        ('ALBI grade 2-3',      'ALBI_grade_2-3'),
    ]

    fig = plt.figure(figsize=(10.5, 11.0))
    outer_gs = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.30)

    # sg_data['treat'] 是 R 端翻转后的编码：treat=1 为延迟(deferred)、treat=0 为同期(concurrent)。
    COLORS_KM = [ARM_COLORS['concurrent'], ARM_COLORS['deferred']]
    LABELS_KM = {0: TREAT_LABEL, 1: CTRL_LABEL}
    LS_KM     = {0: '-', 1: '--'}

    for panel_idx, (sg_name, file_suffix) in enumerate(KM_SUBGROUPS):
        csv_path = os.path.join(CMP_RES_DIR, f'ow_weighted_ids_{file_suffix}.csv')
        if not os.path.exists(csv_path):
            print(f'   Warning: {csv_path} not found')
            continue

        sg_data = pd.read_csv(csv_path)

        inner_gs = outer_gs[panel_idx // 2, panel_idx % 2].subgridspec(
            2, 1, height_ratios=[4.5, 1.0], hspace=0.05)
        ax_km   = fig.add_subplot(inner_gs[0])
        ax_risk = fig.add_subplot(inner_gs[1])

        kmf_dict = {}
        for grp_val in [0, 1]:
            sub = sg_data[sg_data['treat'] == grp_val]
            kmf = KaplanMeierFitter()
            kmf.fit(sub['os_months'], sub['event'], label=LABELS_KM[grp_val])
            kmf_dict[grp_val] = kmf

            t     = kmf.survival_function_.index.values
            s     = kmf.survival_function_.iloc[:, 0].values
            ci_lo = kmf.confidence_interval_.iloc[:, 0].values
            ci_hi = kmf.confidence_interval_.iloc[:, 1].values
            n     = len(sub)

            ax_km.step(t, s, where='post', color=COLORS_KM[grp_val],
                       linewidth=2.0, linestyle=LS_KM[grp_val],
                       label=f'{LABELS_KM[grp_val]} (n={n})')
            ax_km.fill_between(t, ci_lo, ci_hi, step='post',
                               alpha=0.08, color=COLORS_KM[grp_val])

        max_t = sg_data['os_months'].quantile(0.95)
        xlim  = min(max(max_t, 24), 36)

        ax_km.set_xlim(0, xlim)
        ax_km.set_ylim(-0.02, 1.05)
        ax_km.set_ylabel('Overall Survival Probability')
        ax_km.yaxis.set_major_locator(mticker.MultipleLocator(0.2))
        ax_km.set_xticks(RISK_TIMES)
        ax_km.tick_params(labelbottom=False)
        ax_km.legend(loc='upper right', fontsize=8, handlelength=2.0, frameon=False)

        panel_label = chr(65 + panel_idx)
        ax_km.text(-0.12, 1.08, panel_label, transform=ax_km.transAxes,
                   fontsize=12, fontweight='bold', va='top')
        ax_km.set_title(sg_name, fontweight='bold', pad=8, fontsize=11)

        ow_row = df_ow[df_ow['Subgroup'] == sg_name]
        if not ow_row.empty:
            r = ow_row.iloc[0]
            hr_ow   = float(r['HR_OW'])
            ci95_lo = float(r['CI95_lo_OW'])
            ci95_hi = float(r['CI95_hi_OW'])
            p_ow    = float(r['P_OW'])
            med_c   = float(r['Median_OS_concurrent'])
            med_t   = float(r['Median_OS_deferred'])
            p_str   = 'P < 0.001' if p_ow < 0.001 else f'P = {p_ow:.3f}'
            stats_lines = [
                f'OW HR = {hr_ow:.2f} (95% CI {ci95_lo:.2f}\u2013{ci95_hi:.2f})',
                p_str,
                f'Median OS: {med_c:.1f} vs {med_t:.1f} mo',
            ]
            ax_km.text(0.97, 0.05, '\n'.join(stats_lines),
                       transform=ax_km.transAxes,
                       fontsize=8, va='bottom', ha='right', bbox=STATS_BOX,
                       linespacing=1.4)

        # ── 风险表 ──
        ax_risk.set_xlim(0, xlim)
        n_groups = 2
        ax_risk.set_ylim(-0.8, n_groups + 0.9)
        ax_risk.axis('off')

        ax_risk.text(xlim / 2, n_groups + 0.05, 'No. at risk',
                     ha='center', va='top', fontsize=8.5,
                     color='#666666', style='italic')

        # KM 的 x 轴刻度数字：ax_km 关了 labelbottom、ax_risk 又是 axis('off')，
        # 原实现从未画过时间数字。此处按 Fig 2 KM 的样式在风险表顶部补画。
        for t_pt in RISK_TIMES:
            if t_pt > xlim:
                continue
            ax_risk.text(t_pt, n_groups + 0.55, str(int(t_pt)),
                         ha='center', va='center', fontsize=8, color='#222222')

        for grp_val in [0, 1]:
            kmf = kmf_dict[grp_val]
            y_row = n_groups - grp_val - 0.8
            for t_pt in RISK_TIMES:
                if t_pt > xlim:
                    break
                idx = kmf.event_table.index[kmf.event_table.index <= t_pt]
                n_at_risk = int(kmf.event_table.loc[idx[-1], 'at_risk']) if len(idx) else 0
                ax_risk.text(t_pt, y_row, str(n_at_risk),
                             ha='center', va='center', fontsize=8.5,
                             color=COLORS_KM[grp_val], fontweight='bold')

        ax_risk.text(xlim / 2, -0.65, 'Time (months)',
                     ha='center', va='center', fontsize=11, color='#333333')

    plt.savefig(os.path.join(CMP_FIG_DIR, f'ow_subgroup_km_curves_{CMP_TAG}.pdf'),
                bbox_inches='tight', pad_inches=0.1)
    plt.savefig(os.path.join(CMP_FIG_DIR, f'ow_subgroup_km_curves_{CMP_TAG}.png'),
                dpi=300, bbox_inches='tight', pad_inches=0.1)
    plt.close(fig)
    print(f'   KM 曲线已保存: {os.path.join(CMP_FIG_DIR, f"ow_subgroup_km_curves_{CMP_TAG}")}.pdf/.png')

    print('\n\u2705 全部完成！')
