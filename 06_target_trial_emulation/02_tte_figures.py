"""
Publication-quality figures for the IT-Rules TTE applied across multiple cohorts.
Reads CSV outputs from 01_tte_engine.R and generates figures per cohort.
Uses the display label "Biomarker-deferred" (instead of "Dynamic"); the early
arm label is per-cohort via LABEL_EARLY_BY_COHORT.
Main-text TTE figure only: the in-figure arm label reads
"Biomarker-deferred", while prose/captions/supplement keep "biomarker-guided".

Usage:
  # Single cohort folder
  python 02_tte_figures.py <cohort_output_folder>

  # Or no arg: process all cohorts in DEFAULT_COHORTS under IT_RULES_R_cohorts/
  # (Folder name is historical; renaming is non-trivial — see README.)
  python 02_tte_figures.py
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
SCRIPT_DIR   = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = WORKSPACE
DEFAULT_BASE = os.path.join(PROJECT_ROOT, 'output', 'step3_tte',
                            'IT_RULES_R_cohorts')

from palette import ARM_COLORS

# 双臂配色取自 common/palette.py 的单一真相源，与 Fig 4 亚组图统一：
# 冷蓝 = biomarker-deferred / deferred，暖赭 = concurrent / early。
COLOR_DYN   = ARM_COLORS['deferred']
COLOR_EARLY = ARM_COLORS['concurrent']
COLOR_GRAY  = '#8491B4'
COLOR_GREEN = '#00A087'
GRAY_DARK   = '#333333'
GRAY_MED    = '#666666'
GRAY_LIGHT  = '#999999'
GRAY_VLIGHT = '#CCCCCC'

STATS_BOX = dict(boxstyle='round,pad=0.45', facecolor='white',
                 edgecolor=GRAY_VLIGHT, alpha=0.96, linewidth=0.6)

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 10,
    'axes.labelsize': 11,
    'axes.titlesize': 12,
    'xtick.labelsize': 9,
    'ytick.labelsize': 9,
    'legend.fontsize': 9,
    'axes.linewidth': 0.8,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'xtick.major.width': 0.8,
    'ytick.major.width': 0.8,
    'xtick.major.size': 3.5,
    'ytick.major.size': 3.5,
    'xtick.minor.size': 1.8,
    'ytick.minor.size': 1.8,
    'lines.linewidth': 2.0,
    'lines.markersize': 4,
    'legend.frameon': False,
    'legend.borderpad': 0.3,
    'legend.handlelength': 2.0,
    'figure.dpi': 150,
    'savefig.dpi': 600,
    'savefig.bbox': 'tight',
    'savefig.pad_inches': 0.05,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'axes.grid': False,
})

RISK_TIMES = [0, 6, 12, 18, 24, 30, 36]
KM_MAX     = 36

# ── 每个臂的四种写法集中在一张表里────────────────────────────────────
# 原先 full / short / favor / axis 分散在六个并行字典里，同一个臂因此在一张图里
# 出现四个名字：标题 `Early concurrent ICI`、图例 `Early Combination`、
# 风险表 `Early combo`、轴标 `early combination`；队列 D 更把试验臂写成
# `ICI alone`，与八组命名里的 `HAIC alone` 撞概念（读者会理解成「不做 HAIC」）。
#
# 现在每个臂只有一条记录，四种写法必须一起改：
#   full  —— 图例（与面板标题同名）
#   short —— 风险表行标签与 ΔRMST 轴标，是 full 的前缀式截断，不另起炉灶
#   favor —— 「Favors …」文案（单列，避免对含缩写的标签 .lower() 把 ICI 写成 ici）
# 图内一律用 `Biomarker-deferred`，图外的 `biomarker-guided` 不受影响。
def _arm(full, short, favor):
    return {'full': full, 'short': short, 'favor': favor}


DYN_DEFAULT   = _arm('Biomarker-deferred ICI', 'Biomarker-deferred',
                     'biomarker-deferred ICI')
EARLY_DEFAULT = _arm('Early concurrent ICI', 'Early concurrent',
                     'early concurrent ICI')

ARM_LABELS = {
    'cohort_7group_psm02': {
        'dyn':   DYN_DEFAULT,
        'early': EARLY_DEFAULT,
    },
    # 该队列两臂都带 `+ antiangiogenic`，「Favors …」只保留区分性的那半——
    # 带上共有部分两行会在森林图轴下相撞（实测 B 面板左右两串直接叠字）。
    'cohort_3matched': {
        'dyn':   _arm('Biomarker-deferred ICI + antiangiogenic', 'Biomarker-deferred',
                      'biomarker-deferred'),
        'early': _arm('Early concurrent ICI + antiangiogenic', 'Early concurrent',
                      'early concurrent'),
    },
    'cohort_adaptiveI_vs_triplet': {
        'dyn':   DYN_DEFAULT,
        'early': _arm('Early concurrent ICI + antiangiogenic', 'Early concurrent',
                      'early concurrent ICI + T'),
    },
    # 该队列的「early」槽位装的其实是第二个 biomarker-deferred 臂，不是同期组。
    'cohort_C_ici_t0': {
        'dyn':   _arm('ICI, antiangiogenic deferred', 'T deferred', 'deferred antiangiogenic'),
        'early': _arm('ICI + antiangiogenic within 30 d', 'T with ICI', 'antiangiogenic with ICI'),
    },
    'cohort_deferredI_vs_deferredIT': {
        'dyn':   _arm('Biomarker-deferred ICI', 'Deferred ICI', 'deferred ICI'),
        'early': _arm('Biomarker-deferred ICI + antiangiogenic', 'Deferred ICI + T',
                      'deferred ICI + antiangiogenic'),
    },
}

COHORT_TITLES = {
    'cohort_C_ici_t0'             : 'Antiangiogenic deferred  vs  started with ICI',
    # 小标题一律写成「谁 vs 谁」；触发规则细节移到图注，不再挤在标题里。
    'cohort_3matched'             : 'Biomarker-deferred ICI + antiangiogenic  vs  Early concurrent ICI + antiangiogenic',
    'cohort_7group_psm02'         : 'Biomarker-deferred ICI  vs  Early concurrent ICI',
    'cohort_adaptiveI_vs_triplet' : 'Biomarker-deferred ICI  vs  Early concurrent ICI + antiangiogenic',
    'cohort_deferredI_vs_deferredIT': 'Biomarker-deferred ICI  vs  Biomarker-deferred ICI + antiangiogenic',
}

# Cohorts A, B, C, D of the paper
DEFAULT_COHORTS = ('cohort_7group_psm02', 'cohort_3matched', 'cohort_C_ici_t0', 'cohort_adaptiveI_vs_triplet')


def fmt_p(p):
    if pd.isna(p):
        return ''
    if p < 0.001:
        return 'P < 0.001'
    return f'P = {p:.3f}'


def fmt_p_val(p):
    if pd.isna(p):
        return 'NA'
    if p < 0.001:
        return '<0.001'
    return f'{p:.3f}'


def save_fig(fig, out_dir, name):
    for ext in ('.pdf', '.png'):
        path = os.path.join(out_dir, name + ext)
        fig.savefig(path, dpi=600, bbox_inches='tight', pad_inches=0.05)
        print(f"  Saved: {path}")
    plt.close(fig)


def render_cohort(r_dir):
    """Generate all figures for a single cohort output folder."""
    if not os.path.isdir(r_dir):
        print(f"  [SKIP] directory does not exist: {r_dir}")
        return

    cohort_name = os.path.basename(r_dir.rstrip(os.sep))
    # 探索性重跑的目录带后缀（_m17 / _pre3 / _preit / _plrchg_only ...）。
    # 按最长前缀回退到基准队列名，否则会退回默认标签而把队列 D 错标成
    # 「Biomarker-deferred vs Early Combination」。
    key = cohort_name
    if key not in COHORT_TITLES:
        cands = [k for k in COHORT_TITLES if cohort_name.startswith(k)]
        if cands:
            key = max(cands, key=len)
            print(f"  [label] {cohort_name} -> 沿用 {key} 的标签")
    cohort_title = COHORT_TITLES.get(key, cohort_name)
    arms = ARM_LABELS.get(key, {'dyn': DYN_DEFAULT, 'early': EARLY_DEFAULT})
    label_dyn,   label_dyn_short,   favor_dyn   = (arms['dyn']['full'],
                                                  arms['dyn']['short'],
                                                  arms['dyn']['favor'])
    label_early, label_early_short, favor_early = (arms['early']['full'],
                                                   arms['early']['short'],
                                                   arms['early']['favor'])
    # 轴标用 short：ΔRMST 与 HR 的轴标题横向空间有限，全称会被裁掉。
    axis_dyn, axis_early = label_dyn_short, label_early_short
    print("=" * 70)
    print(f"Cohort: {cohort_name}  ({cohort_title})")
    print(f"Reading from: {r_dir}")
    print("=" * 70)

    main_res = pd.read_csv(os.path.join(r_dir, 'R_main_results.csv'))
    rmst_df  = pd.read_csv(os.path.join(r_dir, 'R_Table3_RMST.csv'))
    sens_df  = pd.read_csv(os.path.join(r_dir, 'R_Table4_sensitivity.csv'))
    km_dyn   = pd.read_csv(os.path.join(r_dir, 'km_dynamic.csv'))
    km_early = pd.read_csv(os.path.join(r_dir, 'km_early_combo.csv'))
    risk_tbl = pd.read_csv(os.path.join(r_dir, 'R_risk_table.csv'))
    clone_df = pd.read_csv(os.path.join(r_dir, 'R_clone_dataset.csv'))

    hr         = main_res['HR'].iloc[0]
    hr_lo      = main_res['HR_lo'].iloc[0]
    hr_hi      = main_res['HR_hi'].iloc[0]
    hr_p       = main_res['HR_p'].iloc[0]
    n_dyn      = int(main_res['n_dyn'].iloc[0])
    n_early    = int(main_res['n_early'].iloc[0])
    ess_dyn    = main_res['ess_dyn'].iloc[0]
    ess_early  = main_res['ess_early'].iloc[0]
    ph_p = main_res['ph_test_p'].iloc[0] if 'ph_test_p' in main_res.columns else np.nan

    rmst24 = rmst_df[rmst_df['tau'] == 24].iloc[0]

    # ── Figure 1: KM curves ──────────────────────────────────────────────────
    print("--- Figure 1: KM survival curves ---")
    # 160 mm 主图（Figure 5）一行的左半：KM 约 3.5 in 宽，字号即印刷磅值
    fig1 = plt.figure(figsize=(3.5, 2.85))
    gs1  = fig1.add_gridspec(2, 2, height_ratios=[4.2, 1.15],
                             width_ratios=[3.1, 10.0], hspace=0.16, wspace=0.05)
    ax_km = fig1.add_subplot(gs1[0, 1])
    ax_lb = fig1.add_subplot(gs1[1, 0])
    ax_rt = fig1.add_subplot(gs1[1, 1])

    mask_d = km_dyn['time']   <= KM_MAX + 0.5
    mask_e = km_early['time'] <= KM_MAX + 0.5
    t_d = km_dyn['time'][mask_d].values;  s_d = km_dyn['surv'][mask_d].values
    t_e = km_early['time'][mask_e].values; s_e = km_early['surv'][mask_e].values

    ax_km.step(t_d, s_d, where='post', color=COLOR_DYN, linewidth=1.2,
               linestyle='-',  label=f'{label_dyn} (n = {n_dyn:,})')
    ax_km.step(t_e, s_e, where='post', color=COLOR_EARLY, linewidth=1.2,
               linestyle='--', label=f'{label_early} (n = {n_early:,})')

    # 原有的 ±0.04 固定宽度阴影已删除：它不是计算得到的
    # 置信区间，画在加权 KM 上会被读成 95% CI。

    ax_km.set_xlim(0, KM_MAX + 0.5)
    ax_km.set_ylim(-0.02, 1.05)
    ax_km.set_ylabel('Overall Survival Probability', fontsize=7.5)
    # 3.5 in 宽放不下队列 B 的长标题：在 "vs" 处折行（只加换行，不改字）
    title_txt = cohort_title if len(cohort_title) <= 52 else cohort_title.replace('  vs  ', '\nvs ')
    ax_km.set_title(f'IPCW-Weighted Kaplan-Meier Curves\n'
                    f'{title_txt}',
                    fontweight='bold', pad=5, fontsize=7.5)
    ax_km.set_xticks(RISK_TIMES)
    ax_km.yaxis.set_major_locator(mticker.MultipleLocator(0.2))
    ax_km.yaxis.set_minor_locator(mticker.MultipleLocator(0.1))
    ax_km.tick_params(axis='both', which='both', direction='out', labelsize=7,
                      width=0.6)
    ax_km.tick_params(axis='both', which='major', length=2.5)
    ax_km.tick_params(axis='both', which='minor', length=1.3)
    for sp in ('left', 'bottom'):
        ax_km.spines[sp].set_linewidth(0.6)
    ax_km.legend(loc='lower left', bbox_to_anchor=(0.0, 0.0), fontsize=6,
                 frameon=False, handlelength=2.2, borderpad=0.2,
                 labelspacing=0.3)

    # 主图不再标 PH test P 值（Schoenfeld 诊断已在补充材料
    # Fig. S44/S54/S64/S74 完整呈现）；统计框改为底部锚定在图例之上，避免遮住
    # early 臂在 24–36 mo 的曲线尾部。
    # 160 mm 版面下三行框会压到 early 臂尾部：P 并入 HR 行（与右侧森林图标题同式）
    ann_lines = [
        f'HR = {hr:.2f} (95% CI {hr_lo:.2f}\u2013{hr_hi:.2f}),  {fmt_p(hr_p)}',
        f'\u0394RMST (24 mo) = {rmst24["delta"]:+.2f} mo '
        f'({rmst24["ci_lo"]:+.2f}, {rmst24["ci_hi"]:+.2f})',
    ]
    ax_km.text(0.99, 0.185, '\n'.join(ann_lines),
               transform=ax_km.transAxes,
               fontsize=6, va='bottom', ha='right',
               bbox={**STATS_BOX, 'boxstyle': 'round,pad=0.3'},
               linespacing=1.2)

    risk_d = risk_tbl[risk_tbl['arm'] == 'dynamic'].copy()
    risk_e = risk_tbl[risk_tbl['arm'] == 'early_combo'].copy()

    ax_lb.set_xlim(0, 1); ax_lb.set_ylim(0, 3.0); ax_lb.axis('off')
    y_dyn, y_early = 1.7, 0.85
    ax_lb.text(0.98, 2.55, 'No. at risk',
               ha='right', va='center', fontsize=6.5,
               color=GRAY_DARK, fontweight='bold')
    ax_lb.text(0.98, y_dyn, label_dyn_short,
               ha='right', va='center', fontsize=6,
               color=COLOR_DYN, fontweight='bold')
    ax_lb.text(0.98, y_early, label_early_short,
               ha='right', va='center', fontsize=6,
               color=COLOR_EARLY, fontweight='bold')

    ax_rt.set_xlim(0, KM_MAX + 0.5); ax_rt.set_ylim(0, 3.0); ax_rt.axis('off')
    for t_pt in RISK_TIMES:
        row_d = risk_d[risk_d['time'] == t_pt]
        row_e = risk_e[risk_e['time'] == t_pt]
        n_d = int(row_d['n_at_risk'].iloc[0]) if len(row_d) else 0
        n_e = int(row_e['n_at_risk'].iloc[0]) if len(row_e) else 0
        # t=0 那一列左对齐：居中会让四位数（如 1,589）向左越出 ax_rt，
        # 直接顶到左边 ax_lb 的行标签上，实测渲染成 `Early combo1,589`。
        ha0 = 'left' if t_pt == RISK_TIMES[0] else 'center'
        ax_rt.text(t_pt, y_dyn,   f'{n_d:,}',
                   ha=ha0, va='center', fontsize=6.5,
                   color=COLOR_DYN, fontweight='bold')
        ax_rt.text(t_pt, y_early, f'{n_e:,}',
                   ha=ha0, va='center', fontsize=6.5,
                   color=COLOR_EARLY, fontweight='bold')

    ax_rt.text(KM_MAX / 2, 0.05, 'Time from first ICI dose (months)' if key == 'cohort_C_ici_t0'
               else 'Time from first HAIC (months)',
               ha='center', va='center', fontsize=7.5, color=GRAY_DARK)
    save_fig(fig1, r_dir, 'R_Fig1_KM_full')

    # ── Figure 2: delta RMST forest plot ─────────────────────────────────────
    print("--- Figure 2: delta RMST forest plot ---")
    # 行标签只写 τ：「delta RMST」已在 x 轴标题里，160 mm 版面放不下两处重复
    labels = [f'\u03c4 = {int(r["tau"])} mo' for _, r in rmst_df.iterrows()]
    ests  = rmst_df['delta'].tolist()
    lo_ci = rmst_df['ci_lo'].tolist()
    hi_ci = rmst_df['ci_hi'].tolist()
    pvals = rmst_df['p'].tolist()
    n_items = len(labels)

    # 160 mm 主图（Figure 5）一行的右半。数值放在轴右侧固定成列（原来紧跟在 CI 右端，
    # 窄 CI 时压到菱形上），横轴只按数据范围取，不再为文字预留空白。
    import matplotlib.transforms as mtransforms
    fig2, ax_f = plt.subplots(figsize=(2.95, 2.65))
    fig2.subplots_adjust(left=0.19, right=0.47, top=0.84, bottom=0.31)
    y_pos = np.arange(n_items)[::-1].astype(float)
    col_x = mtransforms.blended_transform_factory(fig2.transFigure, ax_f.transData)

    for i in range(n_items):
        yi  = y_pos[i]
        est = ests[i]; cli = lo_ci[i]; chi = hi_ci[i]; p = pvals[i]
        col = COLOR_DYN if est >= 0 else COLOR_EARLY
        ax_f.plot([cli, chi], [yi, yi], color=col, linewidth=1.2,
                  solid_capstyle='round', zorder=3)
        ax_f.scatter([est], [yi], marker='D', s=24, color=col, zorder=5,
                     edgecolors='white', linewidths=0.4)
        ax_f.text(0.50, yi, f'{est:+.2f} ({cli:+.2f}, {chi:+.2f})', transform=col_x,
                  ha='left', va='center', fontsize=6, color=GRAY_DARK)
        ax_f.text(0.995, yi, fmt_p(p), transform=col_x,
                  ha='right', va='center', fontsize=6, color=GRAY_DARK)
    hdr_y = n_items - 0.45
    ax_f.text(0.50, hdr_y, '\u0394RMST, mo (95% CI)', transform=col_x,
              ha='left', va='center', fontsize=6, fontweight='bold', color=GRAY_MED)
    ax_f.text(0.995, hdr_y, 'P', transform=col_x, ha='right', va='center',
              fontsize=6, fontweight='bold', color=GRAY_MED, style='italic')

    ax_f.axvline(x=0, color='#555555', linestyle='--', linewidth=0.6, zorder=1)
    ax_f.set_yticks(y_pos)
    ax_f.set_yticklabels(labels, fontsize=6.5)
    ax_f.tick_params(axis='x', labelsize=6.5, length=2.5, width=0.6)
    ax_f.spines['bottom'].set_linewidth(0.6)
    ax_f.set_xlabel(f'\u0394RMST (months)\n{axis_dyn} \u2212 {axis_early}', fontsize=6.5,
                    labelpad=2)
    fig2.text(0.5, 0.985,
              f'HR = {hr:.2f} (95% CI {hr_lo:.2f}\u2013{hr_hi:.2f}),  {fmt_p(hr_p)}',
              ha='center', va='top', fontsize=7, fontweight='bold')

    xl = min(min(lo_ci), 0) - 0.6
    xr = max(max(hi_ci), 0) + 0.6
    ax_f.set_xlim(xl, xr)
    ax_f.set_ylim(-0.6, n_items - 0.1)

    # 两段放不进同一行：左段贴轴左、右段贴轴右，上下错开一行
    ax_f.annotate(f'\u2190 Favors {favor_early}', xy=(0, 0), xycoords='axes fraction',
                  xytext=(0, -36), textcoords='offset points', ha='left', va='center',
                  fontsize=6, color=COLOR_EARLY)
    ax_f.annotate(f'Favors {favor_dyn} \u2192', xy=(1, 0), xycoords='axes fraction',
                  xytext=(0, -44), textcoords='offset points', ha='right', va='center',
                  fontsize=6, color=COLOR_DYN)
    ax_f.spines['left'].set_visible(False)
    ax_f.tick_params(left=False)
    save_fig(fig2, r_dir, 'R_Fig2_forest')

    # ── eFigure: Weight diagnostics ──────────────────────────────────────────
    print("--- eFigure: Weight diagnostics ---")
    fig_d, axes = plt.subplots(1, 2, figsize=(7.0, 3.0))
    plt.subplots_adjust(wspace=0.38)

    for ax_idx, (col_name, title, panel) in enumerate([
        ('sw_ipcw', 'IPCW Weight Distribution\n(Truncated at 99th Percentile)', 'A'),
        ('sw',      'Primary Weight Distribution\n(IPCW-Only)', 'B'),
    ]):
        ax = axes[ax_idx]
        for arm_name, color, lbl in [
            ('dynamic',     COLOR_DYN,   label_dyn),
            ('early_combo', COLOR_EARLY, label_early),
        ]:
            ws = clone_df.loc[clone_df['arm'] == arm_name, col_name].values
            ws = ws[np.isfinite(ws)]
            if len(ws) == 0:
                continue
            ax.hist(ws, bins=60, alpha=0.55, color=color, label=lbl,
                    density=True, edgecolor='white', linewidth=0.3)
            try:
                from scipy.stats import gaussian_kde
                kde = gaussian_kde(ws, bw_method=0.25)
                x_grid = np.linspace(ws.min(), ws.max(), 300)
                ax.plot(x_grid, kde(x_grid), color=color, linewidth=1.5, alpha=0.9)
            except Exception:
                pass

        ax.set_xlabel('Weight', fontsize=10)
        ax.set_ylabel('Density', fontsize=10)
        ax.set_title(title, fontsize=9.5, fontweight='bold', pad=8)
        ax.legend(fontsize=8, frameon=False)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.text(-0.12, 1.08, panel, transform=ax.transAxes,
                fontsize=10, fontweight='bold', va='top')
        if col_name == 'sw':
            ax.text(0.97, 0.95,
                    f'ESS: {label_dyn_short} = {ess_dyn:.0f}\n'
                    f'ESS: {label_early_short} = {ess_early:.0f}',
                    transform=ax.transAxes, fontsize=8,
                    va='top', ha='right', bbox=STATS_BOX)
    save_fig(fig_d, r_dir, 'R_eFig_diagnostics')

    # ── eFigure: Sensitivity forest ──────────────────────────────────────────
    print("--- eFigure: Sensitivity forest plot ---")
    sens_valid = sens_df.dropna(subset=['HR']).copy().reset_index(drop=True)
    n_s = len(sens_valid)

    fig_s, ax_s = plt.subplots(figsize=(6.5, 0.65 * n_s + 2.0))
    y_s = np.arange(n_s)[::-1].astype(float)

    for i, row in sens_valid.iterrows():
        yi  = y_s[i]
        est = row['HR']; cli = row['CI_lo']; chi = row['CI_hi']; p = row['P']
        col = COLOR_DYN if est < 1 else COLOR_EARLY
        is_primary = (i == 0)
        lw = 2.2 if is_primary else 1.8
        ms = 90  if is_primary else 65
        ax_s.plot([cli, chi], [yi, yi], color=col, linewidth=lw,
                  solid_capstyle='round', zorder=3,
                  alpha=1.0 if is_primary else 0.75)
        ax_s.scatter([est], [yi], marker='D', s=ms, color=col, zorder=5,
                     edgecolors='white', linewidths=0.8,
                     alpha=1.0 if is_primary else 0.80)
        p_str = fmt_p_val(p)
        ax_s.text(chi + 0.03, yi,
                  f'{est:.2f} ({cli:.2f}, {chi:.2f})   P = {p_str}',
                  va='center', fontsize=8.5, color=GRAY_DARK)

    ax_s.axvline(x=1.0, color='#555555', linestyle='--', linewidth=0.9, zorder=1)
    ax_s.set_yticks(y_s)
    ax_s.set_yticklabels(sens_valid['analysis'].tolist(), fontsize=9)
    ax_s.set_xlabel(f'Hazard Ratio ({axis_dyn} vs {axis_early})', fontsize=10)
    ax_s.set_title('Sensitivity Analyses', fontsize=11, fontweight='bold', pad=10)

    xl_s = sens_valid['CI_lo'].min() - 0.15
    xr_s = sens_valid['CI_hi'].max() + max(2.0, (sens_valid['CI_hi'].max()
                                                  - sens_valid['CI_lo'].min()) * 0.7)
    ax_s.set_xlim(xl_s, xr_s)
    ax_s.set_ylim(-0.8, n_s - 0.2)
    ax_s.text(0.5, -0.12,
              f'<- Favors {favor_dyn}          Favors {favor_early} ->',
              transform=ax_s.transAxes, ha='center', fontsize=8.5, color=GRAY_MED)
    ax_s.spines['left'].set_visible(False)
    ax_s.tick_params(left=False)
    ax_s.axhspan(y_s[0] - 0.45, y_s[0] + 0.45,
                 color='#F5F5F5', zorder=0, alpha=0.7)
    ax_s.text(xl_s + 0.02, y_s[0] + 0.5, 'Primary',
              fontsize=7.5, color=GRAY_MED, style='italic', va='bottom')
    save_fig(fig_s, r_dir, 'R_eFig_sensitivity_forest')

    print(f"[{cohort_name}] figures complete -> {r_dir}")


def main():
    if len(sys.argv) > 1 and str(sys.argv[1]).strip():
        target = os.path.abspath(str(sys.argv[1]).strip())
        render_cohort(target)
        return
    # No arg: process all default cohorts
    for sub in DEFAULT_COHORTS:
        render_cohort(os.path.join(DEFAULT_BASE, sub))


if __name__ == '__main__':
    main()
