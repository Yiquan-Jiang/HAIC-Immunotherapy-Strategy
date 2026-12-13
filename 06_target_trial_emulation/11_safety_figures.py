"""Laboratory-safety figures of the target trial emulations (Cohorts A-D), from 10_laboratory_safety.R.

  eFig_safety_cif               cumulative incidence of the first grade >=3 laboratory abnormality, days 0-180
  eFig_safety_risk_differences  risk differences (biomarker-guided / deferred minus comparator)
Cohort C: time zero = first ICI dose, deferred vs. immediate antiangiogenic therapy (03_tte_cohort_c_first_ici.R).
"""
import os
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)

V2 = os.path.join(WORKSPACE, 'output', 'step3_tte', 'laboratory_safety' + os.environ.get('TOX_SUF', ''))
OUT = V2

plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
                     'font.size': 7.5, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                     'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'pdf.fonttype': 42, 'svg.fonttype': 'none'})
BLUE, RUST, GREY = '#2e5e7e', '#9e4b33', '#555555'
MM = 1 / 25.4
MINUS = '−'
COHORTS = ['A', 'B', 'C', 'D']
ARMS = {'A': ('Biomarker-guided deferred ICI', 'Early ICI'),
        'B': ('Biomarker-guided deferred ICI + antiangiogenic', 'Early ICI + antiangiogenic'),
        'C': ('ICI, antiangiogenic therapy deferred', 'ICI + antiangiogenic therapy within 30 d'),
        'D': ('Biomarker-guided deferred ICI', 'Early ICI + antiangiogenic')}

e1 = pd.read_csv(os.path.join(V2, 'E1_grade3_lab_cif.csv'))
e4 = pd.read_csv(os.path.join(V2, 'E4_early_death.csv'))
E = {(r.cohort, 'E1|%s|%d|diff' % (r.item, r.window_d)): (r.diff * 100, r.lo * 100, r.hi * 100) for r in e1.itertuples()}
E.update({(r.cohort, 'E4|%d|diff' % r.day): (r.diff * 100, r.lo * 100, r.hi * 100) for r in e4.itertuples()})
cur = pd.read_csv(os.path.join(V2, 'cif_curves.csv'))
nar = pd.read_csv(os.path.join(V2, 'cif_n_at_risk.csv'))


def f1(x):
    s = '%.1f' % x
    s = '0.0' if s == '-0.0' else s
    return s.replace('-', MINUS)


def save(fig, name):
    for ext, kw in (('png', dict(dpi=600)), ('pdf', {}), ('tif', dict(dpi=600, pil_kwargs={'compression': 'tiff_lzw'}))):
        fig.savefig(os.path.join(OUT, '%s.%s' % (name, ext)), **kw)
    plt.close(fig)


# ============================================================================ cumulative incidence
fig = plt.figure(figsize=(160 * MM, 172 * MM))
# rows: curves A/B, gap for x label, numbers at risk A/B, spacer, curves C/D, gap, numbers at risk C/D
gs = GridSpec(7, 2, figure=fig, height_ratios=[4.2, 0.42, 0.78, 0.55, 4.2, 0.42, 0.78], hspace=0.0, wspace=0.17,
              left=0.155, right=0.985, top=0.965, bottom=0.01)
ANNOT_Y = {'A': 0.04, 'B': 0.83, 'C': 0.04, 'D': 0.04}          # B: curves cross the lower-right corner
for i, k in enumerate(COHORTS):
    r0, c = (0 if i < 2 else 4), i % 2
    ax = fig.add_subplot(gs[r0, c]); axr = fig.add_subplot(gs[r0 + 2, c])
    for arm, col, ls in (('dynamic', BLUE, '-'), ('early_combo', RUST, '--')):
        d = cur[(cur.cohort == k) & (cur.arm == arm)].sort_values('day')
        ax.fill_between(d.day, d.lo * 100, d.hi * 100, step='post', color=col, alpha=0.14, lw=0)
        ax.step(d.day, d.cif * 100, where='post', color=col, ls=ls, lw=1.1)
    ax.axvline(90, color='#999999', lw=0.6, ls=':', zorder=0)
    ax.set_xlim(0, 180); ax.set_ylim(0, 60)
    ax.set_xticks(range(0, 181, 30)); ax.set_yticks(range(0, 61, 10))
    ax.tick_params(pad=1.5)
    ax.spines[['top', 'right']].set_visible(False)
    if c == 0:
        ax.set_ylabel('Cumulative incidence of grade \u22653\nlaboratory abnormality, %', labelpad=2)
    ax.set_xlabel('Days from first ICI dose' if k == 'C' else 'Days from first HAIC', labelpad=1.5)
    ax.text(-0.36 if c == 0 else -0.12, 1.07, k, transform=ax.transAxes, fontsize=10, fontweight='bold', va='top')
    ax.set_title('Cohort %s' % k, fontsize=8, fontweight='bold', loc='left', pad=3)
    lab_d, lab_e = ARMS[k]
    ax.legend([Line2D([], [], color=BLUE, lw=1.1), Line2D([], [], color=RUST, lw=1.1, ls='--')],
              [lab_d, lab_e], loc='upper left', frameon=False, fontsize=6.6, handlelength=2.2,
              borderaxespad=0.2, labelspacing=0.3)
    d90, d180 = E[(k, 'E1|any|90|diff')], E[(k, 'E1|any|180|diff')]
    ax.text(0.98, ANNOT_Y[k], 'Difference at 90 d, %s (95%% CI, %s to %s)\nDifference at 180 d, %s (95%% CI, %s to %s)'
            % tuple(f1(v) for v in d90 + d180), transform=ax.transAxes, ha='right',
            va='top' if ANNOT_Y[k] > 0.5 else 'bottom', fontsize=6.4, linespacing=1.35)
    # numbers at risk (row labels once per figure row, in the left column; colours identify the arms)
    axr.set_xlim(0, 180); axr.set_ylim(-0.45, 2.45); axr.axis('off')
    tr = axr.get_yaxis_transform()
    if c == 0:
        axr.text(-0.075, 2.0, 'No. at risk', transform=tr, ha='right', va='center', fontsize=6.6, fontweight='bold')
    rl = ('Deferred', 'Within 30 d') if k == 'C' else ('Biomarker-guided', 'Comparator')
    for y, arm, col, lab in ((1.05, 'dynamic', BLUE, rl[0]), (0.1, 'early_combo', RUST, rl[1])):
        if c == 0:
            axr.text(-0.075, y, lab, transform=tr, ha='right', va='center', color=col, fontsize=6.6)
        n = nar[(nar.cohort == k) & (nar.arm == arm)].sort_values('day')
        for day, v in zip(n.day, n.n):
            axr.text(day, y, '{:,}'.format(v), ha='center', va='center', color=col, fontsize=6.6)
save(fig, 'eFig_safety_cif')

# ============================================================================ risk differences
ROWS = [('h', 'Primary endpoint'), ('E1|any|90', 'Any grade ≥3 abnormality, 90 d'),
        ('h', 'Secondary endpoint'), ('E1|any|180', 'Any grade ≥3 abnormality, 180 d'),
        ('h', 'Exploratory endpoints'),
        ('E1|alt|90', 'ALT increased, 90 d'), ('E1|ast|90', 'AST increased, 90 d'),
        ('E1|tbil|90', 'Blood bilirubin increased, 90 d'), ('E1|creatinine|90', 'Creatinine increased, 90 d'),
        ('E1|plt|90', 'Platelet count decreased, 90 d'), ('E1|neut|90', 'Neutrophil count decreased, 90 d'),
        ('E1|hb|90', 'Anemia, 90 d'), ('E4|90', 'All-cause death, 90 d'), ('E4|180', 'All-cause death, 180 d')]
TIER = {}
t = None
for key, _ in ROWS:
    if key == 'h':
        t = _
    else:
        TIER[key] = t
HEAD = {'A': 'Deferred ICI vs.\nearly ICI', 'B': 'Deferred vs. early\nICI + antiangiogenic',
        'C': 'Antiangiogenic deferred\nvs. within 30 d of\nfirst ICI dose', 'D': 'Deferred ICI vs.\nearly ICI +\nantiangiogenic'}
ys = list(range(len(ROWS)))[::-1]
H_MM = 95                                             # mm
fig = plt.figure(figsize=(160 * MM, H_MM * MM))
gs = GridSpec(1, 4, figure=fig, left=0.345, right=0.985, top=1 - 17.7 / H_MM, bottom=12.5 / H_MM, wspace=0.12)
for i, k in enumerate(COHORTS):
    ax = fig.add_subplot(gs[0, i])
    lo_all, hi_all = [], []
    for y, (key, lab) in zip(ys, ROWS):
        if key == 'h':
            if i == 0:
                ax.text(-0.04, y, lab, transform=ax.get_yaxis_transform(), ha='right', va='center',
                        fontsize=7.5, fontweight='bold', clip_on=False)
            continue
        if i == 0:
            ax.text(-0.04, y, '   ' + lab, transform=ax.get_yaxis_transform(), ha='right', va='center',
                    fontsize=7.2, clip_on=False)
        v, lo, hi = E[(k, key + '|diff')]
        lo_all.append(lo); hi_all.append(hi)
        if key.startswith('E1|'):
            it, wd = key.split('|')[1:]
            row = e1[(e1.cohort == k) & (e1['item'] == it) & (e1.window_d == int(wd))].iloc[0]
            if row.events_dynamic + row.events_early == 0:
                ax.text(0, y, 'No events', ha='center', va='center', fontsize=6.2, color=GREY, style='italic')
                continue
        tier = TIER[key]
        ax.plot([lo, hi], [y, y], color=BLUE, lw=0.9, solid_capstyle='butt')
        if tier.startswith('Primary'):
            ax.plot(v, y, marker='D', ms=4.6, color=BLUE, mec=BLUE)
        elif tier.startswith('Secondary'):
            ax.plot(v, y, marker='o', ms=4.0, color=BLUE, mec=BLUE)
        else:
            ax.plot(v, y, marker='o', ms=3.8, mfc='white', mec=BLUE, mew=0.9)
    ax.axvline(0, color='#888888', lw=0.6, ls='--', zorder=0)
    span = max(-min(lo_all), max(hi_all))
    ax.set_xlim(min(lo_all) - 0.12 * span, max(hi_all) + 0.12 * span)
    rng = max(hi_all) - min(lo_all)
    ax.xaxis.set_major_locator(MultipleLocator(20 if rng > 45 else 10 if rng > 16 else 5 if rng > 9 else 2))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, _: ('%g' % x).replace('-', MINUS)))
    ax.set_ylim(-0.7, len(ROWS) - 0.4); ax.set_yticks([])
    for s in ('top', 'right', 'left'):
        ax.spines[s].set_visible(False)
    for y, (key, _) in zip(ys, ROWS):
        if key == 'h':
            ax.axhspan(y - 0.5, y + 0.5, color='#f0f0f0', lw=0, zorder=-1)
    ax.tick_params(axis='x', pad=1.5)
    ax.annotate(HEAD[k], xy=(0.5, 1.0), xycoords='axes fraction', xytext=(0, 4), textcoords='offset points',
                ha='center', va='bottom', fontsize=6.6, linespacing=1.15)
    ax.set_title('Cohort %s' % k, fontsize=8, fontweight='bold', pad=27)
fig.text((0.345 + 0.985) / 2, 3.64 / H_MM, 'Risk difference, first-named minus second-named strategy, percentage points',
         ha='center', va='center', fontsize=7.5)
save(fig, 'eFig_safety_risk_differences')
print('Written to', OUT)
