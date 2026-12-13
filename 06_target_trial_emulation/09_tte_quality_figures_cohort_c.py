"""Quality figures for Cohort C (time zero = first ICI dose after induction HAIC).

Antiangiogenic therapy started within 30 days of the first ICI dose (file token "early_combo") vs deferred beyond
day 30 or never (token "dynamic"). Inputs: output of 03_tte_cohort_c_first_ici.R (engine-format folder
IT_RULES_R_cohorts/cohort_C_ici_t0 and cohortC_ici_t0/qc) and of 08_tte_ph_panels.R. The weight and follow-up
summaries that the engine writes for the other cohorts are derived here with the same formulas; figures 05, 06, 08
and 09 are drawn by 04_tte_quality_figures.py, figures 01-04 and 07 here.
"""
import importlib
import os
import sys
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
q = importlib.import_module('04_tte_quality_figures')

C = 'cohort_C_ici_t0'
CDIR = os.path.join(q.COHORT_BASE, C)
QC = os.path.join(WORKSPACE, 'output', 'step3_tte', 'cohortC_ici_t0', 'qc')
G = 30
LAB_DEF, LAB_IMM = 'Antiangiogenic deferred', 'Antiangiogenic within 30 d'
q.COHORT_LABEL[C] = 'Cohort C, time zero = first ICI dose'
q.LABEL_DYN_BY_COHORT[C] = LAB_DEF
q.LABEL_EARLY_BY_COHORT[C] = LAB_IMM
q.RX_TEXT[C] = ('antiangiogenic within 30 d', 'antiangiogenic deferred')   # only read before the row override

# ── engine-format diagnostics from the Cohort C clone data ──────────────────
cl = pd.read_csv(os.path.join(CDIR, 'R_clone_dataset.csv'))
pp = pd.read_csv(os.path.join(CDIR, 'R_person_period.csv'))
diag, quant, red, ess_t, cens_t, fu, rkm = [], [], [], [], [], [], []
grid = np.linspace(0, cl.os_m.max(), 40)
for a in ('dynamic', 'early_combo'):
    x = cl[cl.arm == a]; w = x.sw.values; n = len(x)
    ess = w.sum() ** 2 / (w ** 2).sum()
    r = dict(arm=a, n=n, mean_w=w.mean(), sd_w=w.std(ddof=1), cv=w.std(ddof=1) / w.mean(), min_w=w.min(),
             median_w=np.median(w), p95=np.quantile(w, .95), p99=np.quantile(w, .99), max_w=w.max(),
             pct_gt_10=100 * (w > 10).mean(), pct_gt_20=100 * (w > 20).mean(), ESS=ess, ESS_ratio=ess / n,
             uncens_rate=(x.censored == 0).mean())
    r['ESS_status'] = ('good' if r['ESS_ratio'] > .8 else 'acceptable' if r['ESS_ratio'] > .5 else
                       'WARNING' if r['ESS_ratio'] > .3 else 'SEVERE')
    diag.append(r)
    quant.append(dict(arm=a, **{k: np.quantile(w, p) for k, p in
                                (('p01', .01), ('p05', .05), ('p25', .25), ('p50', .5), ('p75', .75),
                                 ('p95', .95), ('p99', .99), ('p995', .995))}))
    fl = []
    if abs(r['mean_w'] - 1) > .10: fl.append(f"mean(sw)={r['mean_w']:.2f} deviates from 1.0")
    if r['max_w'] > 50: fl.append(f"max={r['max_w']:.1f} (>50)")
    if r['p99'] > 20: fl.append(f"p99={r['p99']:.1f} (>20)")
    if r['cv'] > 1: fl.append(f"CV={r['cv']:.2f} (>1.0)")
    if r['pct_gt_10'] > 1: fl.append(f"{r['pct_gt_10']:.2f}% weights >10")
    if r['ESS_ratio'] < .3: fl.append(f"ESS/N={r['ESS_ratio']:.2f} SEVERE")
    elif r['ESS_ratio'] < .5: fl.append(f"ESS/N={r['ESS_ratio']:.2f} WARNING")
    red.append(dict(arm=a, n_flags=len(fl), flags=' | '.join(fl) if fl else 'None'))
    xp = pp[pp.arm == a]
    for t in grid:   # TV mode: weights of the rows at risk at t
        m = (xp.start == 0) if t <= 0 else ((xp.start < t) & (xp.stop >= t))
        sw = xp.sw[m].values
        e_ = sw.sum() ** 2 / (sw ** 2).sum() if len(sw) else np.nan
        ess_t.append(dict(arm=a, t=t, n_at_risk=len(sw), ESS_at_t=e_, ESS_ratio_at_t=e_ / len(sw) if len(sw) else np.nan))
        k = int(((x.censored == 1) & (x.os_m <= t)).sum())
        cens_t.append(dict(arm=a, t=t, n_censored_by_t=k, cum_cens_prop=k / n))
    qs = np.quantile(x.os_m, [.25, .5, .75])
    fu.append(dict(arm=a, arm_label=LAB_DEF if a == 'dynamic' else LAB_IMM, n_total=n, n_events=int(x.event.sum()),
                   n_artificial_censor=int(((x.censored == 1) & (x.event == 0)).sum()),
                   n_admin_censor=int(((x.censored == 0) & (x.event == 0)).sum()),
                   median_fu_months=round(qs[1], 2), iqr_lo_months=round(qs[0], 2), iqr_hi_months=round(qs[2], 2),
                   max_fu_months=round(x.os_m.max(), 2), person_months=round(x.os_m.sum(), 1)))
    # reverse Kaplan-Meier (censoring is the event)
    tt = np.sort(x.os_m.unique()); s = 1.0; rows = [(0.0, 1.0)]
    for t in tt:
        at = (x.os_m >= t).sum(); ev = ((x.os_m == t) & (x.event == 0)).sum()
        if ev:
            s *= 1 - ev / at
        rows.append((t, s))
    rkm += [dict(arm=a, time=t, surv=s_) for t, s_ in rows]
for name, df in (('R_IPCW_diagnostics', diag), ('R_IPCW_weight_quantiles', quant), ('R_IPCW_red_flags', red),
                 ('R_IPCW_time_varying_ESS', ess_t), ('R_IPCW_censoring_curve', cens_t),
                 ('R_followup_summary', fu), ('R_followup_reverse_km', rkm)):
    pd.DataFrame(df).to_csv(os.path.join(CDIR, name + '.csv'), index=False)
# files the shared loader requires but this design does not use
for name, cols in (('R_eTable5_SMD', ['variable', 'SMD_unadjusted', 'SMD_after_IPTW']),
                   ('R_Table2_baseline', ['Variable']), ('R_trigger_table', ['patient_id'])):
    p = os.path.join(CDIR, name + '.csv')
    if not os.path.exists(p):
        pd.DataFrame(columns=cols).to_csv(p, index=False)

d = q.load_cohort(CDIR)
pw = pd.read_csv(os.path.join(QC, 'patient_weights.csv'))
adh = pd.read_csv(os.path.join(QC, 'clone_adherence.csv'))
bal = pd.read_csv(os.path.join(QC, 'balance_smd.csv'))
n_elig = len(pw)
n_day0 = int((pw.s == 0).sum())
n_1_30 = int(((pw.s > 0) & (pw.s <= G)).sum())

# ── 01 protocol ────────────────────────────────────────────────────────────────────────────────────────
q.ROWS_OVERRIDE[C] = [
    ('Eligibility', 'Adults with high-risk unresectable HCC starting ICI after induction HAIC, no prior '
     'antiangiogenic therapy',
     'Patients of the study cohort with first-line HAIC from January 2019, whose first '
     'ICI dose came more than 14 days after '
     f'the first HAIC, with no antiangiogenic therapy before it and follow-up beyond it (N = {n_elig:,})'),
    ('Time zero (T0)', 'Date of randomisation', 'Date of the first ICI dose'),
    ('Strategies', '(A) Start an antiangiogenic agent with ICI\n(B) Defer the antiangiogenic agent',
     f'(A) Antiangiogenic therapy started within {G} days of the first ICI dose\n'
     f'(B) No antiangiogenic therapy within {G} days (later start allowed)'),
    ('Assignment', 'Random (1:1)', 'Clone every patient into both arms; a clone that departs from its '
     f'strategy within the {G}-day grace period is artificially censored'),
    ('Confounding', 'Balanced by randomisation',
     'Stabilised IPCW from covariates at T0: baseline tumour burden; AFP, PIVKA-II, ALBI, platelets and NLR in the '
     '30 days before ICI; HAIC cycles and days from first HAIC; calendar year of ICI. Deferred arm: pooled logistic '
     f'over day 0 and days 1–{G}; immediate arm: logistic at day {G}. Truncated at the 99th percentile'),
    ('Grace period', 'None (instantaneous start)', f'{G} days from the first ICI dose for both strategies'),
    ('Follow-up', 'From randomisation to death / censoring',
     'From T0 to death or censoring (3-year horizon from first HAIC, as in the main analysis)'),
    ('Outcome', 'Overall survival (OS)', 'Same: all-cause death; OS in months from T0'),
    ('Causal contrast', 'ITT comparison: HR + KM',
     'Per-protocol contrast under CCW: weighted Cox HR + weighted KM + RMST at 6, 12 and 24 months'),
    ('Analysis', 'Cox PH', 'Weighted Cox (robust SE, clustered by patient) + weighted KM + RMST; 500 patient-level '
     'bootstrap replicates with weights re-estimated; PH check by cox.zph; E-value'),
    ('Identifying\nassumptions',
     'Guaranteed by randomisation (exchangeability)\nand protocol-defined intervention (consistency);\n'
     'positivity by design (1:1 allocation)',
     'Exchangeability: censoring weights on T0 covariates, including calendar year; baseline-only model and '
     'E-value as checks.\nPositivity: predicted probability of each strategy shown in eFig_04; weights truncated '
     'at the 99th percentile.\nConsistency: strategies fixed by the start date of the antiangiogenic agent '
     'relative to the first ICI dose (eFig_07).'),
]
q.FOOTER01_OVERRIDE[C] = ('CCW = Clone-Censor-Weight. IPCW = inverse-probability-of-censoring weights. ICI = immune '
                          'checkpoint inhibitor. Missing T0 laboratory values were set to the cohort median, with '
                          'missing-indicators for AFP and PIVKA-II.\nAligns with TARGET Statement item 6 (JAMA 2025; '
                          'PMID 40903028).')
q.plot_fig01_target_trial(d)


# ── 02 CCW process ─────────────────────────────────────────────────────────────────────────────────────
def fig02():
    fig = plt.figure(figsize=(8.0, 8.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[0.85, 1.6], hspace=0.30)
    ax = fig.add_subplot(gs[0]); ax.set_xlim(-0.5, 11); ax.set_ylim(-0.2, 3.2); ax.axis('off')
    q.panel_label(ax, 'A', x=-0.02, y=1.10)
    ax.text(5.25, 3.05, 'Clone-Censor-Weight (CCW) Timeline', ha='center', fontsize=10.5, fontweight='bold',
            color=q.GRAY_DARK)
    t0, g30, end = 0.5, 3.0, 10.4
    for x, lab in ((t0, 'T0\n(first ICI dose)'), (g30, f'+{G} d\n(grace, both strategies)'), (end, 'Event / censor')):
        ax.plot([x, x], [0.05, 2.55], color=q.GRAY_VLIGHT, lw=0.8, zorder=0)
        ax.text(x, -0.05, lab, ha='center', va='top', fontsize=7.0, color=q.GRAY_MED)

    def track(y, color, label, marks):
        ax.add_patch(FancyBboxPatch((t0, y - 0.18), end - t0, 0.36, boxstyle='round,pad=0.02', facecolor=color,
                                    alpha=0.18, edgecolor=color, linewidth=0.6))
        ax.add_patch(Rectangle((t0, y - 0.18), g30 - t0, 0.36, alpha=0.15, facecolor=color, edgecolor='none'))
        ax.text(t0 - 0.15, y, label, ha='right', va='center', fontsize=8.5, fontweight='bold', color=color)
        for x, txt in marks:
            ax.scatter([x], [y], s=24, color=color, zorder=4, edgecolors='white', linewidths=0.6)
            ax.text(x, y + 0.30, txt, ha='center', va='bottom', fontsize=6.8, color=color, fontweight='bold')
    track(2.0, q.COLOR_DYN, LAB_DEF, [(t0, 'Clone'), (g30, 'No antiangiogenic\nby day 30'), (end, 'OS endpoint')])
    track(0.85, q.COLOR_EARLY, LAB_IMM, [(t0, 'Clone'), ((t0 + g30) / 2, 'Start\nantiangiogenic'),
                                          (end, 'OS endpoint')])

    ax2 = fig.add_subplot(gs[1]); ax2.set_xlim(0, 10); ax2.set_ylim(0, 100); ax2.axis('off')
    q.panel_label(ax2, 'B', x=-0.02, y=1.04)
    ax2.text(5, 97, 'Patient Flow with Clone, Censor, and Outcomes', ha='center', fontsize=10.5, fontweight='bold',
             color=q.GRAY_DARK)

    def box(x, y, w, h, txt, fc, ec, fontsize=8.5, bold=False, color=q.GRAY_DARK):
        ax2.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle='round,pad=0.10', facecolor=fc,
                                     edgecolor=ec, linewidth=1.0, zorder=3))
        ax2.text(x, y, txt, ha='center', va='center', fontsize=fontsize, fontweight='bold' if bold else 'normal',
                 zorder=4, linespacing=1.5, color=color)

    def arrow(x1, y1, x2, y2, color=q.GRAY_DARK, lw=1.2):
        ax2.annotate('', xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle='->', color=color, lw=lw))
    box(5, 89, 4.4, 9, f'Eligible cohort:  n = {n_elig:,}', '#E3F2FD', '#1565C0', fontsize=9.5, bold=True)
    ax2.text(5, 86.5, '(Cloned into both arms at the first ICI dose)', ha='center', va='center', fontsize=7.6,
             color=q.GRAY_MED, style='italic', zorder=5)
    arrow(5, 84.0, 2.5, 79.5, lw=1.4); arrow(5, 84.0, 7.5, 79.5, lw=1.4)
    box(2.5, 76, 3.6, 7, f'{LAB_DEF}\nn = {n_elig:,}', '#FDE8E8', q.COLOR_DYN, fontsize=9, bold=True,
        color=q.COLOR_DYN)
    box(7.5, 76, 3.6, 7, f'{LAB_IMM}\nn = {n_elig:,}', '#E8EAF6', q.COLOR_EARLY, fontsize=9, bold=True,
        color=q.COLOR_EARLY)
    arrow(2.5, 72, 2.5, 68.5, color=q.COLOR_DYN); arrow(7.5, 72, 7.5, 68.5, color=q.COLOR_EARLY)
    cd_ = cl[cl.arm == 'dynamic']; ci_ = cl[cl.arm == 'early_combo']
    box(2.5, 59.5, 3.6, 16,
        f'Antiangiogenic with first ICI dose\n(censored at T0): {n_day0:,}\n'
        f'Antiangiogenic on days 1–{G} (censored): {int(cd_.censored.sum()):,}\n'
        f'Events (deaths): {int(cd_.event.sum()):,}   ESS = {d.ess_dyn:.0f}',
        '#FDE8E8', q.COLOR_DYN, fontsize=7.4, color=q.COLOR_DYN)
    box(7.5, 59.5, 3.6, 16,
        f'Antiangiogenic within {G} d: {n_day0 + n_1_30:,}\n'
        f'No antiangiogenic by day {G}\n(censored at day {G}): {int(ci_.censored.sum()):,}\n'
        f'Events (deaths): {int(ci_.event.sum()):,}   ESS = {d.ess_early:.0f}',
        '#E8EAF6', q.COLOR_EARLY, fontsize=7.4, color=q.COLOR_EARLY)
    arrow(2.5, 50.5, 5, 42); arrow(7.5, 50.5, 5, 42)
    r24 = d.rmst[d.rmst.tau == 24].iloc[0]

    def step(k, t):
        k = k.sort_values('time'); i = np.searchsorted(k.time.values, t, side='right') - 1
        return float(k.surv.iloc[max(i, 0)])
    s_d, s_i = step(d.km_dyn, 24.0), step(d.km_early, 24.0)
    box(5, 33, 9.0, 16,
        'Weighted Cox (robust SE) + cox.zph + E-value\n'
        f'Relative:  HR = {d.hr:.2f} (95% CI {d.hr_lo:.2f}–{d.hr_hi:.2f}), {q.fmt_p(d.hr_p)}   |   '
        f'E-value = {d.evalue:.2f}\n'
        f'Absolute:  ΔRMST(24mo) = {r24.delta:+.2f} mo (95% CI {r24.ci_lo:+.2f}, {r24.ci_hi:+.2f})   ·   '
        f'Δ24-mo OS = {(s_d - s_i) * 100:+.1f}% ({s_d * 100:.1f}% vs {s_i * 100:.1f}%)',
        '#E8F5E9', '#2E7D32', fontsize=8.2, bold=True)
    if d.ph_violated:
        ax2.text(5, 17, f'⚠  PH assumption violated (cox.zph {q.fmt_p(d.ph_p)})', ha='center', fontsize=8.5,
                 color='#922B21', bbox=q.WARN_BOX)
    else:
        ax2.text(5, 17, f'✓  PH assumption holds (cox.zph {q.fmt_p(d.ph_p)})', ha='center', fontsize=8.5,
                 color='#117864', bbox=q.OK_BOX)
    ax2.text(5, 6, f'Time zero: first ICI dose (first HAIC from 2019; ICI > 14 d after first HAIC)  |  Grace: {G} d\n'
             'IPCW from T0 covariates incl. calendar year, truncated at 99th percentile  |  Bootstrap: 500 '
             '(weights re-estimated)  |  RMST τ: 6, 12, 24 mo',
             ha='center', va='center', fontsize=7.4, color=q.GRAY_MED, style='italic', linespacing=1.6)
    fig.suptitle(f'Clone-Censor-Weight Process — {d.label}', fontsize=11.5, fontweight='bold', y=1.00)
    q.save_fig(fig, CDIR, 'eFig_Quality_02_CCW')


fig02()

# ── 03 balance ─────────────────────────────────────────────────────────────────────────────────────────
LAB = {'age': 'Age', 'sex_male': 'Male sex', 'tumor_size': 'Tumour size', 'multifocal': 'Multifocal tumour',
       'pvtt_vp12': 'PVTT Vp1/2', 'pvtt_vp34': 'PVTT Vp3/4', 'metastasis': 'Extrahepatic metastasis',
       'lymph_node': 'Lymph-node metastasis', 'ascites_y': 'Ascites', 'varices_y': 'Varices',
       'log_afp_t0': 'log AFP at T0', 'afp_t0_miss': 'AFP at T0 missing', 'log_pivka_t0': 'log PIVKA-II at T0',
       'pivka_t0_miss': 'PIVKA-II at T0 missing', 'albi_t0': 'ALBI score at T0', 'plt_t0_100': 'Platelets at T0',
       'log_nlr_t0': 'log NLR at T0', 'log_tI': 'log days from first HAIC to ICI',
       'haic_cycles': 'HAIC cycles before ICI', 'yr_2021_22': 'ICI in 2021–2022', 'yr_2023p': 'ICI in 2023 or later'}


def fig03():
    b = bal.copy(); b['u'] = b.smd_unweighted.abs(); b['w'] = b.smd_weighted.abs()
    b = b.sort_values('u').reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(6.4, 6.6))
    y = np.arange(len(b))
    for i, r in b.iterrows():
        ax.plot([r.w, r.u], [i, i], color=q.GRAY_VLIGHT, lw=0.8, zorder=1)
    ax.scatter(b.u, y, s=34, facecolors='white', edgecolors=q.GRAY_MED, linewidths=1.0, label='Unweighted', zorder=3)
    ax.scatter(b.w, y, s=34, color=q.COLOR_DYN, label='IPCW-weighted', zorder=4)
    ax.axvline(0.1, color=q.GRAY_MED, ls='--', lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels([LAB.get(v, v) for v in b.covariate], fontsize=7.8)
    ax.set_xlabel('Absolute standardized mean difference (|SMD|)')
    ax.legend(fontsize=7.6, frameon=False, loc='lower right')
    ax.text(0.98, 0.10, f'max |SMD|: unweighted {b.u.max():.2f}, weighted {b.w.max():.2f}',
            transform=ax.transAxes, ha='right', fontsize=7.2, bbox=q.STATS_BOX)
    ax.set_title(f'Covariate balance between arms among clones followed beyond day {G}\n'
                 f'({LAB_DEF} vs {LAB_IMM.lower()}) — {d.label}', fontsize=10, fontweight='bold')
    q.save_fig(fig, CDIR, 'eFig_Quality_03_LovePlot')


fig03()


# ── 04 positivity ──────────────────────────────────────────────────────────────────────────────────────
def fig04():
    x = pw.copy(); x['grp'] = np.where(x.started_within_G == 1, 'imm', 'def')
    fig = plt.figure(figsize=(7.8, 4.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 0.95], wspace=0.42)
    bins = np.linspace(0, 1, 26)
    for k, (col, ttl, xl) in enumerate((('p_imm', 'P(start within 30 d)', 'Predicted probability'),
                                        ('h0', 'P(start with first ICI dose)', 'Predicted probability'))):
        ax = fig.add_subplot(gs[k]); q.panel_label(ax, 'AB'[k])
        for g_, lab, c_ in (('imm', f'Started within {G} d (n = {(x.grp == "imm").sum()})', q.COLOR_EARLY),
                            ('def', f'Not started within {G} d (n = {(x.grp == "def").sum()})', q.COLOR_DYN)):
            ax.hist(x.loc[x.grp == g_, col], bins=bins, alpha=0.55, color=c_, label=lab, edgecolor='white', lw=0.3)
        ax.set_xlabel(xl); ax.set_ylabel('Patients'); ax.set_title(ttl, fontsize=9.2, pad=6)
        if k == 0:
            ax.legend(fontsize=6.2, frameon=False, loc='lower center', bbox_to_anchor=(1.1, -0.42), ncol=2)
    ax3 = fig.add_subplot(gs[2]); q.panel_label(ax3, 'C')
    for a, lab, c_ in (('dynamic', LAB_DEF, q.COLOR_DYN), ('early_combo', LAB_IMM, q.COLOR_EARLY)):
        w = cl.loc[cl.arm == a, 'sw']
        ax3.hist(w, bins=np.linspace(0, max(cl.sw.max(), 1) * 1.02, 30), alpha=0.55, color=c_,
                 label=f'{lab}\nmedian {w.median():.2f}, max {w.max():.2f}', edgecolor='white', lw=0.3)
    ax3.set_xlabel('Final stabilised IPCW weight'); ax3.set_ylabel('Clones')
    ax3.legend(fontsize=6.0, frameon=False, loc='upper right'); ax3.set_title('Weight distribution', fontsize=9.2, pad=6)
    fig.suptitle(f'Positivity of the Two Strategies and Weight Distribution — {d.label}', fontsize=11,
                 fontweight='bold', y=1.02)
    q.save_fig(fig, CDIR, 'eFig_Quality_04_PSOverlap')


fig04()

# ── 05, 06, 08, 09 shared ──────────────────────────────────────────────────────────────────────────────
q.plot_fig05_ipcw_diagnostics(d)
q.plot_fig06_ph_timevarying(d)


# ── 07 antiangiogenic timing and adherence ─────────────────────────────────────────────────────────────
def fig07():
    fig = plt.figure(figsize=(8.6, 7.0))
    gs = fig.add_gridspec(2, 2, hspace=0.72, wspace=0.34)
    ax = fig.add_subplot(gs[0, 0]); q.panel_label(ax, 'A')
    s = pw.s.dropna().values
    ax.hist(s[s <= 365], bins=np.arange(0, 366, 15), color=q.COLOR_EARLY, alpha=0.8, edgecolor='white', lw=0.4)
    ax.axvline(G, color='#C0392B', ls='--', lw=0.9)
    ax.text(0.97, 0.95, f'antiangiogenic given: {len(s)} of {n_elig}\nsame day as ICI: {n_day0}\n'
            f'days 1–{G}: {n_1_30}\nafter day {G}: {int((s > G).sum())}', transform=ax.transAxes, ha='right',
            va='top', fontsize=6.6, bbox=q.STATS_BOX)
    ax.set_xlabel('Days from first ICI dose to antiangiogenic start'); ax.set_ylabel('Patients')
    ax.set_title('Antiangiogenic start relative to ICI', fontsize=9.5, pad=6)

    ax2 = fig.add_subplot(gs[0, 1]); q.panel_label(ax2, 'B')
    for g_, lab, c_ in ((1, f'Started within {G} d', q.COLOR_EARLY), (0, f'Not started within {G} d', q.COLOR_DYN)):
        v = pw.loc[pw.started_within_G == g_, 'tI']
        ax2.hist(v[v <= 730], bins=np.arange(0, 731, 30), histtype='step', lw=1.5, color=c_,
                 label=f'{lab}: median {v.median():.0f} d')
    ax2.set_xlabel('Days from first HAIC to first ICI dose'); ax2.set_ylabel('Patients')
    ax2.legend(fontsize=6.4, frameon=False, loc='upper right')
    ax2.set_title('Timing of ICI after induction HAIC', fontsize=9.5, pad=6)

    ax3 = fig.add_subplot(gs[1, 0]); q.panel_label(ax3, 'C')
    yrs = sorted(pw.ici_year.unique()); xx = np.arange(len(yrs)); h = 0.38
    for k, (g_, lab, c_) in enumerate(((1, f'Started within {G} d', q.COLOR_EARLY),
                                       (0, f'Not started within {G} d', q.COLOR_DYN))):
        cnt = pw[pw.started_within_G == g_].ici_year.value_counts()
        ax3.bar(xx + (k - 0.5) * h, [cnt.get(y_, 0) for y_ in yrs], width=h, color=c_, alpha=0.85, label=lab)
    ax3.set_xticks(xx); ax3.set_xticklabels([str(y_) for y_ in yrs], fontsize=7)
    ax3.set_xlabel('Calendar year of first ICI dose'); ax3.set_ylabel('Patients')
    ax3.legend(fontsize=6.4, frameon=False, loc='upper left')
    ax3.set_title('Strategy by calendar year', fontsize=9.5, pad=6)

    ax4 = fig.add_subplot(gs[1, 1]); q.panel_label(ax4, 'D')
    a = adh.copy()
    order = ['Adherent: antiangiogenic with first ICI dose', 'Adherent: antiangiogenic within days 1-30',
             'Adherent: antiangiogenic started after day 30', 'Adherent: no antiangiogenic',
             'Adherent: died or censored before day 30, no antiangiogenic',
             'Non-adherent: antiangiogenic with first ICI dose', 'Non-adherent: antiangiogenic within days 1-30',
             'Non-adherent: no antiangiogenic by day 30']
    col = dict(zip(order, [q.COLOR_GREEN, '#48C9B0', '#7FD4C1', '#A3E4D7', '#BDBDBD', q.COLOR_PURP, '#C39BD3',
                           '#5D6D7E']))
    arms = [('deferred', 'Antiangiogenic\ndeferred'), ('immediate', 'Antiangiogenic\nwithin 30 d')]
    ypos = np.arange(2)[::-1]; seen = set()
    for i, (k_, lbl) in enumerate(arms):
        cn = a[a.arm == k_].adherence.value_counts(); left = 0
        for cat in order:
            v = int(cn.get(cat, 0))
            if not v:
                continue
            ax4.barh(ypos[i], v, left=left, height=0.5, color=col[cat], edgecolor='white', lw=0.6,
                     label=None if cat in seen else cat.replace('days 1-30', 'days 1–30'))
            seen.add(cat)
            if v / n_elig >= 0.07:
                ax4.text(left + v / 2, ypos[i], f'{v}', ha='center', va='center', fontsize=6.6, color='white',
                         fontweight='bold')
            left += v
    ax4.set_yticks(ypos); ax4.set_yticklabels([l for _, l in arms], fontsize=7.5)
    ax4.set_xlabel(f'Number of clones (of {n_elig} cloned into each arm)')
    ax4.legend(fontsize=5.6, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.30), ncol=1)
    ax4.set_title('Strategy adherence and reason for artificial censoring', fontsize=9.5, pad=6)
    fig.suptitle(f'Antiangiogenic Timing and Adherence — {d.label}', fontsize=11.5, fontweight='bold', y=1.00)
    q.save_fig(fig, CDIR, 'eFig_Quality_07_Trigger_Adherence')


fig07()
q.plot_fig08_sensitivity_landscape(d)
q.plot_fig09_followup(d)
