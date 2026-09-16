"""
Thumbnail KM curves for the graphical abstract (high-risk cohort).

Minimal companion to 02_tte_figures.py:
  * square aspect (~3.4 x 3.2 in) so it embeds cleanly into a graphical abstract panel
  * thick curves, large fonts relative to figure size
  * legend + HR + P only (no risk table, no PH/RMST annotation, no big title)
  * arm names and arm colours are IMPORTED from 02_tte_figures.py, so the
    thumbnail can never drift from Figure 5 (author ruling I3 / A5: one name per arm).
    The legend uses each arm's `short` form — the GA panel is space-tight, and the
    "who vs who" is carried by the caption box beneath each panel in the GA itself.
  * filenames written into each cohort's output folder as
    R_Fig1_KM_thumb.png / R_Fig1_KM_thumb.pdf

Usage:
  python 05_tte_figures_thumbnail.py                  # all default cohorts
  python 05_tte_figures_thumbnail.py <cohort_dir>     # single folder
"""
import os
import sys
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
SCRIPT_DIR   = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = WORKSPACE
DEFAULT_BASE = os.path.join(PROJECT_ROOT, 'output', 'step3_tte',
                            'IT_RULES_R_cohorts')

sys.path.insert(0, SCRIPT_DIR)
import importlib as _il
_tte_figures = _il.import_module('02_tte_figures')
_g = globals()
for _n in ('ARM_LABELS', 'DYN_DEFAULT', 'EARLY_DEFAULT', 'COLOR_DYN', 'COLOR_EARLY', 'GRAY_DARK', 'DEFAULT_COHORTS', 'KM_MAX'):
    _g[_n] = getattr(_tte_figures, _n)

XTICKS = [0, 12, 24, 36]
YTICKS = [0.0, 0.25, 0.5, 0.75, 1.0]


def fmt_p(p):
    if pd.isna(p):
        return ''
    if p < 0.001:
        return 'P < 0.001'
    return f'P = {p:.3f}'


def render_thumb(r_dir):
    if not os.path.isdir(r_dir):
        print(f"  [SKIP] missing folder: {r_dir}")
        return

    cohort = os.path.basename(r_dir.rstrip(os.sep))
    arms = ARM_LABELS.get(cohort, {'dyn': DYN_DEFAULT, 'early': EARLY_DEFAULT})

    main_res = pd.read_csv(os.path.join(r_dir, 'R_main_results.csv'))
    km_dyn   = pd.read_csv(os.path.join(r_dir, 'km_dynamic.csv'))
    km_early = pd.read_csv(os.path.join(r_dir, 'km_early_combo.csv'))

    hr    = main_res['HR'].iloc[0]
    hr_lo = main_res['HR_lo'].iloc[0]
    hr_hi = main_res['HR_hi'].iloc[0]
    hr_p  = main_res['HR_p'].iloc[0]

    mask_d = km_dyn['time']   <= KM_MAX + 0.5
    mask_e = km_early['time'] <= KM_MAX + 0.5
    t_d = km_dyn['time'][mask_d].values;   s_d = km_dyn['surv'][mask_d].values
    t_e = km_early['time'][mask_e].values; s_e = km_early['surv'][mask_e].values

    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
    })

    fig, ax = plt.subplots(figsize=(3.4, 3.2))

    ax.step(t_d, s_d, where='post', color=COLOR_DYN, linewidth=3.0,
            solid_capstyle='round', label=arms['dyn']['short'])
    ax.step(t_e, s_e, where='post', color=COLOR_EARLY, linewidth=3.0,
            linestyle=(0, (5, 2)), dash_capstyle='round',
            label=arms['early']['short'])

    ax.set_xlim(0, KM_MAX + 0.2)
    ax.set_ylim(-0.02, 1.04)
    ax.set_xticks(XTICKS)
    ax.set_yticks(YTICKS)
    ax.set_yticklabels(['0', '', '0.5', '', '1.0'])

    ax.set_xlabel('Months from first HAIC', fontsize=11, color=GRAY_DARK,
                  labelpad=4)
    ax.set_ylabel('Overall survival', fontsize=11, color=GRAY_DARK,
                  labelpad=4)

    for spine in ('top', 'right'):
        ax.spines[spine].set_visible(False)
    for spine in ('left', 'bottom'):
        ax.spines[spine].set_linewidth(0.9)
        ax.spines[spine].set_color(GRAY_DARK)
    ax.tick_params(axis='both', which='major', labelsize=10,
                   width=0.9, length=3.5, color=GRAY_DARK)

    leg = ax.legend(loc='upper right', fontsize=9.5, frameon=False,
                    handlelength=1.7, handletextpad=0.6, borderpad=0.0,
                    labelspacing=0.35)
    for txt, col in zip(leg.get_texts(), [COLOR_DYN, COLOR_EARLY]):
        txt.set_color(col)
        txt.set_fontweight('bold')

    hr_line = f'HR {hr:.2f} ({hr_lo:.2f}-{hr_hi:.2f})'
    p_line  = fmt_p(hr_p)
    ax.text(0.04, 0.06, hr_line + '\n' + p_line,
            transform=ax.transAxes,
            fontsize=9.5, fontweight='bold', color=GRAY_DARK,
            va='bottom', ha='left', linespacing=1.35)

    out_base = os.path.join(r_dir, 'R_Fig1_KM_thumb')
    for ext in ('.png', '.pdf'):
        fig.savefig(out_base + ext, dpi=600 if ext == '.png' else 300,
                    bbox_inches='tight', pad_inches=0.05,
                    transparent=False)
        print(f"  Saved: {out_base + ext}")
    plt.close(fig)


def main():
    if len(sys.argv) > 1 and str(sys.argv[1]).strip():
        targets = [os.path.abspath(str(sys.argv[1]).strip())]
    else:
        targets = [os.path.join(DEFAULT_BASE, c) for c in DEFAULT_COHORTS]

    for t in targets:
        print(f"--- thumbnail for {os.path.basename(t)} ---")
        render_thumb(t)


if __name__ == '__main__':
    main()
