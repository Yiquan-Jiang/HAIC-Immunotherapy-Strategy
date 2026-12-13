"""
TTE Quality-Assurance Figures for IT_RULES_R_cohorts
========================================================
Reads the analysis CSVs produced by 01_tte_engine.R and creates
publication-grade supplementary figures that demonstrate the rigour of the
target-trial emulation. Aligned with the TARGET Statement (JAMA 2025,
PMID 40903028, 21-item checklist).

  01    Target-trial specification (hypothetical RCT vs emulated TTE) +
        identifying assumptions row (TARGET item 6)
  02    Clone-Censor-Weight (CCW) timeline + N-flow + dual absolute/relative
        effect estimates (TARGET items 7, 8, 13)
  03    Love plot of SMD before vs after IPTW (TARGET item 9)
  04    Propensity-score overlap / positivity check
  05    IPCW weight diagnostics extended panel
  06    PH-assumption diagnostics + time-varying HR
  07    Trigger-day distribution + trigger-to-add-on delay + adherence stack
  08    Sensitivity landscape (forest, E-value tipping)
  09    Follow-up summary: reverse-KM, median FU, end-of-FU reasons,
        person-time (TARGET item 10)

Needs R_tv_ph_*.csv from 08_tte_ph_panels.R for figure 06. Cohort C (time zero = first ICI dose) is drawn by
09_tte_quality_figures_cohort_c.py with the functions of this file.

Usage
-----
  python 04_tte_quality_figures.py                # Cohorts A, B, D
  python 04_tte_quality_figures.py cohort_7group_psm02
  python 04_tte_quality_figures.py /abs/path/to/cohort_dir
"""
from __future__ import annotations

import os
import sys
import warnings
from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import matplotlib.patches as mpatches
import matplotlib.patheffects as pe
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

warnings.filterwarnings('ignore')

# =============================================================================
# Paths
# =============================================================================
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
SCRIPT_DIR   = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = WORKSPACE
COHORT_BASE  = os.path.join(PROJECT_ROOT, 'output', 'step3_tte',
                            'IT_RULES_R_cohorts')
DEFAULT_COHORTS = ['cohort_7group_psm02', 'cohort_3matched', 'cohort_adaptiveI_vs_triplet']

BASELINE_CSV = os.path.join(PROJECT_ROOT, 'data', 'tidy_data',
                            'HAIC_NO_TACE_4_TIDY_baseline_imputed.csv')

# =============================================================================
# Display labels
# =============================================================================
COHORT_LABEL = {
    'cohort_7group_psm02'        : 'HAIC deferred I biomarker-guided dynamic',
    'cohort_3matched'            : 'HAIC deferred I+T biomarker-guided dynamic',
    'cohort_adaptiveI_vs_triplet': 'HAIC deferred I biomarker-guided dynamic vs Early HAIC+I+T',
    'cohort_deferredI_vs_deferredIT':
        'HAIC deferred I biomarker-guided dynamic vs HAIC deferred I+T biomarker-guided dynamic',
}
# `early_rx` describes what is added in the EARLY arm of each cohort.
COHORT_EARLY_RX = {
    'cohort_7group_psm02'        : 'I',
    'cohort_3matched'            : 'I+T',
    'cohort_adaptiveI_vs_triplet': 'I+T',
    'cohort_deferredI_vs_deferredIT': 'I+T',
}
LABEL_DYN   = 'Biomarker-guided'
LABEL_EARLY = 'Early Combination'

# Per-cohort override for the "early arm" display label.
LABEL_EARLY_BY_COHORT = {
    'cohort_7group_psm02'        : 'Early Combination',
    'cohort_3matched'            : 'Early Combination',
    'cohort_adaptiveI_vs_triplet': 'Early Triplet (HAIC+I+T)',
    'cohort_deferredI_vs_deferredIT': 'Biomarker-guided ICI + antiangiogenic',
}

# Per-cohort override for the "dynamic arm" display label. Needed because in
# cohort_deferredI_vs_deferredIT BOTH arms are biomarker-guided — the contrast is
# add-on type, not timing — so the bare "Biomarker-guided" would name both arms.
# Mirrors display_dyn / display_early in 01_tte_engine.R.
LABEL_DYN_BY_COHORT = {
    'cohort_deferredI_vs_deferredIT': 'Biomarker-guided ICI',
}

# Cohorts in which BOTH arms are biomarker-guided, so the contrast is add-on type
# rather than timing. The protocol-specification and CCW-timeline figures describe a
# 14-day early-combination arm, which does not exist in these cohorts.
BOTH_ARMS_DYNAMIC = {'cohort_deferredI_vs_deferredIT'}
ROWS_OVERRIDE = {}       # cohort -> list of (component, hypothetical RCT, emulated trial) rows for figure 01
FOOTER01_OVERRIDE = {}   # cohort -> footer text for figure 01

# Add-on regimen of (early arm, biomarker-guided arm), and the cohorts whose
# adherence also requires the add-on type (an add-on of the other type within 30 days is a deviation).
RX_TEXT = {'cohort_7group_psm02': ('ICI alone', 'ICI alone'),
           'cohort_3matched': ('ICI + antiangiogenic', 'ICI + antiangiogenic'),
           'cohort_adaptiveI_vs_triplet': ('ICI + antiangiogenic', 'ICI alone')}
STRICT_TYPE = {'cohort_7group_psm02', 'cohort_adaptiveI_vs_triplet'}
# Treatment indicator of the engine's (sensitivity-only) propensity model: any ICI in I_only mode (A, D), ICI + T in B
PS_RX = {'cohort_adaptiveI_vs_triplet': 'I'}

# =============================================================================
# Style
# =============================================================================
COLOR_DYN   = '#E64B35'   # NPG red-orange  - Dynamic / Biomarker-guided
COLOR_EARLY = '#3C5488'   # NPG navy        - Early combination
COLOR_GRAY  = '#8491B4'
COLOR_GREEN = '#00A087'
COLOR_PURP  = '#9B59B6'
COLOR_PINK  = '#AD1457'
COLOR_ORANGE= '#E67E22'
GRAY_DARK   = '#333333'
GRAY_MED    = '#666666'
GRAY_LIGHT  = '#999999'
GRAY_VLIGHT = '#CCCCCC'

STATS_BOX = dict(boxstyle='round,pad=0.45', facecolor='white',
                 edgecolor=GRAY_VLIGHT, alpha=0.96, linewidth=0.6)
WARN_BOX  = dict(boxstyle='round,pad=0.45', facecolor='#FDECEA',
                 edgecolor='#C0392B', alpha=0.96, linewidth=0.8)
OK_BOX    = dict(boxstyle='round,pad=0.45', facecolor='#EAF7EF',
                 edgecolor='#16A085', alpha=0.96, linewidth=0.8)

plt.rcParams.update({
    'font.family': ['Arial', 'DejaVu Sans'],
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 9,
    'axes.labelsize': 9.5,
    'axes.titlesize': 10.5,
    'xtick.labelsize': 8,
    'ytick.labelsize': 8,
    'legend.fontsize': 8,
    'axes.linewidth': 0.7,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'xtick.major.width': 0.7,
    'ytick.major.width': 0.7,
    'xtick.major.size': 3.0,
    'ytick.major.size': 3.0,
    'xtick.minor.size': 1.5,
    'ytick.minor.size': 1.5,
    'lines.linewidth': 1.6,
    'lines.markersize': 4,
    'legend.frameon': False,
    'legend.borderpad': 0.3,
    'legend.handlelength': 1.8,
    'figure.dpi': 150,
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
    'savefig.pad_inches': 0.06,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'axes.grid': False,
})

PANEL_LABEL_KW = dict(fontsize=11, fontweight='bold', va='top')

# =============================================================================
# Helpers
# =============================================================================
def fmt_p(p: float) -> str:
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return ''
    if p < 0.001:
        return 'P < 0.001'
    return f'P = {p:.3f}'


def fmt_p_short(p: float) -> str:
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return 'NA'
    if p < 0.001:
        return '<0.001'
    return f'{p:.3f}'


def panel_label(ax, label: str, x: float = -0.10, y: float = 1.06):
    ax.text(x, y, label, transform=ax.transAxes, **PANEL_LABEL_KW)


def save_fig(fig, out_dir: str, name: str):
    for ext in ('.pdf', '.png'):
        p = os.path.join(out_dir, name + ext)
        fig.savefig(p, dpi=300, bbox_inches='tight', pad_inches=0.06)
    plt.close(fig)
    print(f'  saved: {os.path.join(out_dir, name)}.{{pdf,png}}')


# =============================================================================
# Data container
# =============================================================================
@dataclass
class CohortData:
    cohort: str
    label: str
    early_rx: str
    early_label: str
    dyn_label: str
    both_dynamic: bool
    out_dir: str

    main: pd.DataFrame
    rmst: pd.DataFrame
    sens: pd.DataFrame
    smd:  pd.DataFrame
    base: pd.DataFrame
    clone: pd.DataFrame
    trig: pd.DataFrame
    pway: pd.DataFrame
    km_dyn: pd.DataFrame
    km_early: pd.DataFrame
    risk: pd.DataFrame
    ph_test: pd.DataFrame
    ipcw_diag: pd.DataFrame
    ipcw_q: pd.DataFrame
    ipcw_red: pd.DataFrame
    ipcw_ess_t: pd.DataFrame
    ipcw_cens_t: pd.DataFrame
    fu_summary: pd.DataFrame
    fu_revkm: pd.DataFrame
    miss: pd.DataFrame
    adher: pd.DataFrame

    @property
    def hr(self):       return float(self.main['HR'].iloc[0])
    @property
    def hr_lo(self):    return float(self.main['HR_lo'].iloc[0])
    @property
    def hr_hi(self):    return float(self.main['HR_hi'].iloc[0])
    @property
    def hr_p(self):     return float(self.main['HR_p'].iloc[0])
    @property
    def evalue(self):   return float(self.main['E_value'].iloc[0])
    @property
    def n_eligible(self):  return int(self.main['n_eligible'].iloc[0])
    @property
    def n_dyn(self):       return int(self.main['n_dyn'].iloc[0])
    @property
    def n_early(self):     return int(self.main['n_early'].iloc[0])
    @property
    def events_dyn(self):  return int(self.main['events_dyn'].iloc[0])
    @property
    def events_early(self):return int(self.main['events_early'].iloc[0])
    @property
    def cens_dyn(self):    return int(self.main['censored_dyn'].iloc[0])
    @property
    def cens_early(self):  return int(self.main['censored_early'].iloc[0])
    @property
    def ess_dyn(self):     return float(self.main['ess_dyn'].iloc[0])
    @property
    def ess_early(self):   return float(self.main['ess_early'].iloc[0])
    @property
    def ph_p(self):
        v = self.main['ph_test_p'].iloc[0]
        return float(v) if pd.notna(v) else np.nan
    @property
    def ph_violated(self) -> bool:
        return bool(pd.notna(self.ph_p) and self.ph_p < 0.05)


def load_cohort(cohort_dir: str) -> CohortData:
    cohort = os.path.basename(os.path.normpath(cohort_dir))
    label  = COHORT_LABEL.get(cohort, cohort)
    rx     = COHORT_EARLY_RX.get(cohort, 'I')
    early_label = LABEL_EARLY_BY_COHORT.get(cohort, LABEL_EARLY)
    dyn_label   = LABEL_DYN_BY_COHORT.get(cohort, LABEL_DYN)
    both_dyn    = cohort in BOTH_ARMS_DYNAMIC

    def _read(name, required=True):
        p = os.path.join(cohort_dir, name)
        if not os.path.exists(p):
            if required:
                raise FileNotFoundError(f'Missing required file: {p}')
            return pd.DataFrame()
        return pd.read_csv(p)

    return CohortData(
        cohort=cohort, label=label, early_rx=rx, early_label=early_label,
        dyn_label=dyn_label, both_dynamic=both_dyn,
        out_dir=cohort_dir,
        main = _read('R_main_results.csv'),
        rmst = _read('R_Table3_RMST.csv'),
        sens = _read('R_Table4_sensitivity.csv'),
        smd  = _read('R_eTable5_SMD.csv'),
        base = _read('R_Table2_baseline.csv'),
        clone = _read('R_clone_dataset.csv'),
        trig = _read('R_trigger_table.csv'),
        # pway: pathway table of earlier engine versions; absent now, R_adherence_table.csv is used instead.
        pway = _read('pathway_classification_table.csv', required=False),
        km_dyn   = _read('km_dynamic.csv'),
        km_early = _read('km_early_combo.csv'),
        risk     = _read('R_risk_table.csv'),
        ph_test  = _read('R_cox_zph_test.csv'),
        ipcw_diag   = _read('R_IPCW_diagnostics.csv', required=False),
        ipcw_q      = _read('R_IPCW_weight_quantiles.csv', required=False),
        ipcw_red    = _read('R_IPCW_red_flags.csv', required=False),
        ipcw_ess_t  = _read('R_IPCW_time_varying_ESS.csv', required=False),
        ipcw_cens_t = _read('R_IPCW_censoring_curve.csv', required=False),
        fu_summary  = _read('R_followup_summary.csv', required=False),
        fu_revkm    = _read('R_followup_reverse_km.csv', required=False),
        miss        = _read('R_missingness.csv', required=False),
        # The engine's own verdict per patient and arm, so the figure cannot drift from the
        # censoring that produced the estimate.
        adher       = _read('R_adherence_table.csv', required=False),
    )


# =============================================================================
# main entry
# =============================================================================
def resolve_cohort_dirs(arg: Optional[str]):
    if arg is None:
        return [os.path.join(COHORT_BASE, c) for c in DEFAULT_COHORTS]
    if os.path.isabs(arg) and os.path.isdir(arg):
        return [arg]
    candidate = os.path.join(COHORT_BASE, arg)
    if os.path.isdir(candidate):
        return [candidate]
    raise FileNotFoundError(f'Cohort directory not found: {arg}')


def main(argv):
    arg = argv[1] if len(argv) >= 2 else None
    cohort_dirs = resolve_cohort_dirs(arg)

    for cd in cohort_dirs:
        print('=' * 78)
        print(f'Generating quality figures for: {cd}')
        print('=' * 78)
        data = load_cohort(cd)
        run_all_figures(data)
        print()


def run_all_figures(d: CohortData):
    """Sequentially generates eFig_Quality_01..10 for the cohort."""
    plot_fig01_target_trial(d)
    plot_fig02_ccw_process(d)
    plot_fig03_love_plot(d)
    plot_fig04_ps_overlap(d)
    plot_fig05_ipcw_diagnostics(d)
    plot_fig06_ph_timevarying(d)
    plot_fig07_trigger_adherence(d)
    plot_fig08_sensitivity_landscape(d)
    plot_fig09_followup(d)


# =============================================================================
# Figure stubs (filled in below)
# =============================================================================
def plot_fig01_target_trial(d: CohortData):
    """Hypothetical-RCT vs emulated-TTE protocol comparison table figure."""
    import textwrap as _tw
    rows = [
        ('Eligibility',
         'Adults with high-risk unresectable HCC starting first-line HAIC',
         'Patients of the study cohort starting first-line HAIC from January 2019, '
         'whatever their later treatment'
         + ('; excluded: ICI or antiangiogenic therapy before the first HAIC or without a start date'
            if d.cohort in STRICT_TYPE else '')
         + f' (N = {d.n_eligible:,})'),
        ('Time zero (T0)',
         'Date of randomisation',
         'Date of first HAIC infusion'),
        ('Strategies',
         ('(A) Deferred, biomarker-guided add-on of ICI alone\n'
          '(B) Deferred, biomarker-guided add-on of ICI + antiangiogenic')
         if d.both_dynamic else
         (f'(A) Immediate add-on of {RX_TEXT[d.cohort][0]} at randomisation\n'
          f'(B) Deferred, biomarker-guided add-on of {RX_TEXT[d.cohort][1]} via biomarker triggers'),
         ('(A) Biomarker-guided ICI: add ICI alone once the ICI-alone trigger rules fire\n'
          '(B) Biomarker-guided ICI + antiangiogenic: add both agents once the doublet '
          'trigger rules fire. Both arms use the same two-layer rules (Layer 1: pre-HAIC '
          'bio-flags; Layer 2: post-HAIC AFP/PIVKA) with arm-specific cutpoints; the '
          'contrast is add-on type, not timing')
         if d.both_dynamic else
         (f'(A) Early combination: add {RX_TEXT[d.cohort][0]} within 14 days of T0\n'
          f'(B) Biomarker-guided: add {RX_TEXT[d.cohort][1]} only when triggered '
          '(Layer 1: pre-HAIC bio-flags; Layer 2: post-HAIC AFP/PIVKA)'
          + ('\nAdd-on type ascertained over the 30 days after ICI start; the other '
             'type is a deviation' if d.cohort in STRICT_TYPE else ''))),
        ('Assignment',
         'Random (1:1)',
         'Clone every patient into both strategy arms; assignment '
         'enforced by artificial censoring when a clone violates its strategy'),
        ('Confounding',
         'Balanced by randomisation',
         'Stabilised inverse-probability weights: a day-0 weight for clones that deviate on day 0 '
         '(logistic over all eligible patients) x time-varying IPCW (monthly pooled logistic; baseline covariates, '
         'calendar year of T0, time-updated biomarker changes, HAIC cycles and ALBI; '
         '99th-pctl truncated) corrects for selection from artificial censoring; '
         'baseline IPTW used for sensitivity only'),
        ('Grace period',
         'None (instantaneous start)',
         'Both strategies: 90 days from trigger day (matches clinical workflow); '
         'add-on type ascertained over the 30 days following ICI initiation'
         if d.both_dynamic else
         'Strategy A: 14 days from T0; Strategy B: 90 days from trigger day '
         '(matches clinical workflow)'
         + ('; add-on type: 30 days from ICI start' if d.cohort in STRICT_TYPE else '')),
        ('Follow-up',
         'From randomisation to death / censoring',
         'From T0 to death / loss-to-follow-up / administrative censor'),
        ('Outcome',
         'Overall survival (OS)',
         'Same: all-cause death; OS in months'),
        ('Causal contrast',
         'ITT comparison: HR + KM',
         'Per-protocol contrast under CCW: weighted Cox HR + weighted KM + '
         'RMST as complementary absolute measure (HR read as time-averaged if PH is violated)'),
        ('Analysis',
         'Cox PH with stratification',
         f'Weighted Cox (robust SE) + weighted KM + RMST + 500-iter paired '
         f'bootstrap; PH check by cox.zph; E-value for unmeasured confounding'),
        ('Identifying\nassumptions',
         'Guaranteed by randomisation (exchangeability)\n'
         'and protocol-defined intervention (consistency);\n'
         'positivity by design (1:1 allocation)',
         'Exchangeability: cloning at T0 + time-varying IPCW for selection from artificial '
         'censoring (incl. calendar year); E-value (eFig_08B) for unmeasured confounders.\n'
         'Positivity: T0 from 2019, when early ICI was in routine use; weights truncated at the '
         '99th percentile (PS overlap in eFig_04A/B; weight tails in eFig_05A).\n'
         + ('Consistency: both strategies are biomarker-guided and differ in\n'
            '  add-on type (ICI alone vs ICI + antiangiogenic), each triggered\n'
            '  by its own pre-specified biomarker rules.'
            if d.both_dynamic else
            'Consistency: drug strategies are well defined (early add-on within 14 d; '
            'biomarker-guided add-on triggered by pre-specified biomarker rules'
            + ('; add-on type fixed' if d.cohort in STRICT_TYPE else '') + '; eFig_07).')),
    ]

    rows = ROWS_OVERRIDE.get(d.cohort, rows)

    # Column geometry: x_start, character width to wrap the cell to.
    COL_COMP_X, COL_COMP_W = 0.30, 11
    COL_RCT_X,  COL_RCT_W  = 2.10, 36
    COL_TTE_X,  COL_TTE_W  = 5.90, 44

    def _wrap(text, width):
        """Wrap text to width, preserving any explicit '\n' line breaks."""
        out = []
        for para in text.split('\n'):
            if not para.strip():
                out.append('')
            else:
                out.extend(_tw.wrap(para, width=width) or [para])
        return '\n'.join(out)

    rendered = [(comp, _wrap(rct, COL_RCT_W), _wrap(tte, COL_TTE_W))
                for comp, rct, tte in rows]

    # Per-row height = max line count across the 3 columns \u00d7 per-line height.
    line_h = 0.42
    base_pad = 0.55
    row_heights = []
    for comp, rct, tte in rendered:
        n_lines = max(comp.count('\n') + 1,
                      rct.count('\n') + 1,
                      tte.count('\n') + 1)
        row_heights.append(base_pad + line_h * max(n_lines, 1))
    total_h = sum(row_heights)

    fig, ax = plt.subplots(figsize=(9.6, 0.62 * total_h + 2.0))
    ax.set_xlim(0, 11.0)
    ax.set_ylim(-1.4, total_h + 1.4)
    ax.axis('off')

    # Header
    ax.text(COL_COMP_X, total_h + 0.55, 'Component',
            fontsize=10, fontweight='bold', color=GRAY_DARK, va='center')
    ax.text(COL_RCT_X, total_h + 0.55, 'Hypothetical RCT',
            fontsize=10, fontweight='bold', color=COLOR_EARLY, va='center')
    ax.text(COL_TTE_X, total_h + 0.55, 'Emulated Target Trial (this study)',
            fontsize=10, fontweight='bold', color=COLOR_DYN, va='center')

    # Header rule
    ax.plot([0.20, 10.85], [total_h + 0.25] * 2,
            color=GRAY_DARK, linewidth=0.9)

    # Walk rows top-down using cumulative heights
    cum_top = total_h
    for i, ((comp, rct, tte), h) in enumerate(zip(rendered, row_heights)):
        y_top    = cum_top
        y_bottom = cum_top - h
        y_center = (y_top + y_bottom) / 2
        # Alternating row shading
        if i % 2 == 0:
            ax.add_patch(Rectangle((0.20, y_bottom + 0.05),
                                    10.65, h - 0.10,
                                    facecolor='#F5F5F5',
                                    edgecolor='none', zorder=0))
        ax.text(COL_COMP_X, y_center, comp, fontsize=8.5, fontweight='bold',
                color=GRAY_DARK, va='center')
        ax.text(COL_RCT_X, y_center, rct, fontsize=7.6, color=GRAY_DARK,
                va='center', linespacing=1.35)
        ax.text(COL_TTE_X, y_center, tte, fontsize=7.6, color=GRAY_DARK,
                va='center', linespacing=1.35)
        cum_top = y_bottom

    # Title
    ax.text(5.5, total_h + 1.1,
            f'Target-Trial Specification \u2014 {d.label}',
            ha='center', fontsize=12, fontweight='bold', color=GRAY_DARK)

    # Footer note
    ax.text(0.20, -0.25,
            FOOTER01_OVERRIDE.get(d.cohort) or
            'CCW = Clone-Censor-Weight. IPCW/IPTW = Inverse-Probability of Censoring/Treatment Weights. '
            'PH = proportional hazards. Missing baseline covariates in the censoring and propensity models '
            'were set to the cohort median.\n'
            'Identifying assumptions follow the standard causal-inference triple (Hernán & Robins);\n'
            'this row aligns with TARGET Statement item 6 (JAMA 2025; PMID 40903028).',
            ha='left', fontsize=7, color=GRAY_MED, style='italic', linespacing=1.4)

    save_fig(fig, d.out_dir, 'eFig_Quality_01_TargetTrial')
def plot_fig02_ccw_process(d: CohortData):
    """CCW timeline + N-flow visualisation."""
    fig = plt.figure(figsize=(8.0, 8.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[0.85, 1.6], hspace=0.30)

    # ── Panel A: CCW timeline ────────────────────────────────────────────────
    ax = fig.add_subplot(gs[0])
    ax.set_xlim(-0.5, 11)
    ax.set_ylim(-0.2, 3.2)
    ax.axis('off')
    panel_label(ax, 'A', x=-0.02, y=1.10)
    ax.text(5.25, 3.05,
            'Clone-Censor-Weight (CCW) Timeline',
            ha='center', fontsize=10.5, fontweight='bold', color=GRAY_DARK)

    # Vertical separators (T0 / +14d / +90d-from-trigger / event)
    t0, gA, gB, end = 0.5, 2.0, 5.3, 10.4
    seps = ([(t0, 'T0\n(first HAIC)'),
             (gB, '+90 d from trigger\n(grace, both strategies)'),
             (end, 'Event / censor')]
            if d.both_dynamic else
            [(t0, 'T0\n(first HAIC)'),
             (gA, '+14 d\n(Strategy A grace)'),
             (gB, '+90 d from trigger\n(Strategy B grace)'),
             (end, 'Event / censor')])
    for x, lab in seps:
        ax.plot([x, x], [0.05, 2.55], color=GRAY_VLIGHT, lw=0.8, zorder=0)
        ax.text(x, -0.05, lab, ha='center', va='top', fontsize=7.0,
                color=GRAY_MED)

    # Track bars: top = Biomarker-guided (red-orange), bottom = Early combo (navy)
    def track(y, color, label, xs):
        ax.add_patch(FancyBboxPatch((t0, y - 0.18), end - t0, 0.36,
                                     boxstyle='round,pad=0.02',
                                     facecolor=color, alpha=0.18,
                                     edgecolor=color, linewidth=0.6))
        ax.text(t0 - 0.15, y, label, ha='right', va='center',
                fontsize=8.5, fontweight='bold', color=color)
        for x, txt in xs:
            ax.scatter([x], [y], s=24, color=color, zorder=4, edgecolors='white',
                       linewidths=0.6)
            ax.text(x, y + 0.30, txt, ha='center', va='bottom', fontsize=6.8,
                    color=color, fontweight='bold')

    track(2.0, COLOR_DYN,
          f'{d.dyn_label}', [
              (t0, 'Clone'),
              (gB - 1.2, 'Trigger'),
              (gB, 'Add I' if d.both_dynamic or RX_TEXT.get(d.cohort, ('', ''))[1] == 'ICI alone'
                   else 'Add ' + d.early_rx),
              (end, 'OS endpoint'),
          ])
    # When both arms are biomarker-guided the lower arm is also trigger-driven,
    # so it gets a Trigger mark and the same 90-day grace rather than a 14-day window.
    track(0.85, COLOR_EARLY,
          f'{d.early_label}',
          [(t0, 'Clone'), (gB - 1.2, 'Trigger'), (gB, 'Add I+T'), (end, 'OS endpoint')]
          if d.both_dynamic else
          [(t0, 'Clone'), (gA, 'Add ' + d.early_rx), (end, 'OS endpoint')])

    # Grace span shading
    ax.add_patch(Rectangle((gB - 1.2, 0.67) if d.both_dynamic else (t0, 0.67),
                           1.2 if d.both_dynamic else gA - t0, 0.36, alpha=0.15,
                           facecolor=COLOR_EARLY, edgecolor='none'))
    ax.add_patch(Rectangle((gB - 1.2, 1.82), 1.2, 0.36, alpha=0.15,
                           facecolor=COLOR_DYN, edgecolor='none'))

    ax.text(11.05, 0.85, '90-d\nfrom trigger' if d.both_dynamic else '14-d\nwindow',
            ha='left', va='center',
            fontsize=6.8, color=COLOR_EARLY, fontstyle='italic')
    ax.text(11.05, 2.0, '90-d\nfrom trigger', ha='left', va='center',
            fontsize=6.8, color=COLOR_DYN, fontstyle='italic')

    # ── Panel B: N-flow box diagram ──────────────────────────────────────────
    ax2 = fig.add_subplot(gs[1])
    ax2.set_xlim(0, 10)
    ax2.set_ylim(0, 100)
    ax2.axis('off')
    panel_label(ax2, 'B', x=-0.02, y=1.04)
    ax2.text(5, 97, 'Patient Flow with Clone, Censor, and Outcomes',
             ha='center', fontsize=10.5, fontweight='bold', color=GRAY_DARK)

    def box(x, y, w, h, txt, fc, ec, fontsize=8.5, bold=False, color=GRAY_DARK):
        ax2.add_patch(FancyBboxPatch((x - w/2, y - h/2), w, h,
                                      boxstyle='round,pad=0.10',
                                      facecolor=fc, edgecolor=ec,
                                      linewidth=1.0, zorder=3))
        fw = 'bold' if bold else 'normal'
        ax2.text(x, y, txt, ha='center', va='center',
                 fontsize=fontsize, fontweight=fw, zorder=4,
                 linespacing=1.5, color=color)

    def arrow(x1, y1, x2, y2, color=GRAY_DARK, lw=1.2):
        ax2.annotate('', xy=(x2, y2), xytext=(x1, y1),
                     arrowprops=dict(arrowstyle='->', color=color, lw=lw))

    # ─ Row 1 (top) — Eligible cohort ─
    # Taller box so the "(Cloned into both arms)" caption sits INSIDE the
    # eligible-cohort card. Previously the caption sat between the box and
    # the arrows below it, and the diagonal arrows crossed through the text.
    box(5, 89, 4.4, 9,
        f'Eligible cohort:  n = {d.n_eligible:,}',
        '#E3F2FD', '#1565C0', fontsize=9.5, bold=True)
    ax2.text(5, 86.5, '(Cloned into both arms)',
             ha='center', va='center', fontsize=7.6,
             color=GRAY_MED, style='italic', zorder=5)

    # ─ Row 2 — Strategy arms ─
    arrow(5, 84.0, 2.5, 79.5, lw=1.4)
    arrow(5, 84.0, 7.5, 79.5, lw=1.4)
    # Under CCW every eligible patient is cloned into BOTH arms, so the
    # per-arm clone count equals n_eligible by construction. (Post-filter
    # analytic-sample counts d.n_dyn / d.n_early can differ when month-0
    # artificial censoring drops different clones from each arm — those
    # belong in the censoring/event row below, not in the clone box.)
    box(2.5, 76, 3.6, 7,
        f'{d.dyn_label}\nn = {d.n_eligible:,}',
        '#FDE8E8', COLOR_DYN, fontsize=9, bold=True, color=COLOR_DYN)
    box(7.5, 76, 3.6, 7,
        f'{d.early_label}\nn = {d.n_eligible:,}',
        '#E8EAF6', COLOR_EARLY, fontsize=9, bold=True, color=COLOR_EARLY)

    # ─ Row 3 — Per-arm censoring + events ─
    arrow(2.5, 72, 2.5, 68.5, color=COLOR_DYN)
    arrow(7.5, 72, 7.5, 68.5, color=COLOR_EARLY)
    pct_d = d.cens_dyn / max(d.n_eligible, 1) * 100
    pct_e = d.cens_early / max(d.n_eligible, 1) * 100
    box(2.5, 59.5, 3.6, 16,
        f'Deviated on day 0 (censored at T0): {d.n_eligible - d.n_dyn:,}\n'
        f'Artificially censored later: {d.cens_dyn:,}\n'
        f'Events (deaths): {d.events_dyn:,}\n'
        f'ESS = {d.ess_dyn:.0f}',
        '#FDE8E8', COLOR_DYN, fontsize=7.6, color=COLOR_DYN)
    box(7.5, 59.5, 3.6, 16,
        f'Deviated on day 0 (censored at T0): {d.n_eligible - d.n_early:,}\n'
        f'Artificially censored later: {d.cens_early:,}\n'
        f'Events (deaths): {d.events_early:,}\n'
        f'ESS = {d.ess_early:.0f}',
        '#E8EAF6', COLOR_EARLY, fontsize=7.6, color=COLOR_EARLY)

    # ─ Row 4 — Combine -> primary result (RELATIVE + ABSOLUTE, TARGET item 13)
    arrow(2.5, 50.5, 5, 42)
    arrow(7.5, 50.5, 5, 42)

    # Pull absolute effects: RMST diff at tau=24mo from Table3
    rmst24_txt = ''
    try:
        r24 = d.rmst[d.rmst['tau'] == 24].iloc[0]
        rmst24_txt = (f'\u0394RMST(24mo) = {float(r24["delta"]):+.2f} mo '
                      f'(95% CI {float(r24["ci_lo"]):+.2f}, {float(r24["ci_hi"]):+.2f})')
    except Exception:
        pass

    # 24-mo OS difference from KM step functions
    def _step(km_df, t):
        if km_df is None or km_df.empty: return np.nan
        km = km_df.sort_values('time')
        idx = np.searchsorted(km['time'].values, t, side='right') - 1
        return float(km['surv'].iloc[max(idx, 0)]) if len(km) else np.nan
    s24_dyn = _step(d.km_dyn,   24.0)
    s24_ec  = _step(d.km_early, 24.0)
    os24_txt = ''
    if np.isfinite(s24_dyn) and np.isfinite(s24_ec):
        os24_txt = (f'\u039424-mo OS = {(s24_dyn - s24_ec) * 100:+.1f}% '
                    f'({s24_dyn * 100:.1f}% vs {s24_ec * 100:.1f}%)')

    abs_line = '   \u00B7   '.join([t for t in (rmst24_txt, os24_txt) if t])
    box(5, 33, 9.0, 16,
        f'Weighted Cox (robust SE) + cox.zph + E-value\n'
        f'Relative:  HR = {d.hr:.2f} (95% CI {d.hr_lo:.2f}\u2013{d.hr_hi:.2f}), '
        f'{fmt_p(d.hr_p)}   |   E-value = {d.evalue:.2f}\n'
        f'Absolute:  {abs_line}',
        '#E8F5E9', '#2E7D32', fontsize=8.4, bold=True)

    # \u2500 Row 5 \u2014 PH banner \u2500
    if d.ph_violated:
        ax2.text(5, 17,
                 f'\u26A0  PH assumption violated (cox.zph {fmt_p(d.ph_p)})  '
                 '\u2192  HR read as time-averaged; see time-segmented HR and RMST',
                 ha='center', fontsize=8.5, color='#922B21', bbox=WARN_BOX)
    else:
        ax2.text(5, 17,
                 f'\u2713  PH assumption holds (cox.zph {fmt_p(d.ph_p)})',
                 ha='center', fontsize=8.5, color='#117864', bbox=OK_BOX)

    # \u2500 Row 6 \u2014 Footer parameters \u2500
    ax2.text(5, 6,
             ('Time zero: first HAIC  |  Grace (both strategies): 90 d from trigger\n'
              if d.both_dynamic else
              'Time zero: first HAIC (2019 onward)  |  Strategy A grace: 14 d  |  '
              'Strategy B grace: 90 d from trigger'
              + ('  |  Add-on type: 30 d from ICI start' if d.cohort in STRICT_TYPE else '') + '\n') +
             'Day-0 weight x time-varying IPCW incl. calendar year, truncated at 99th percentile  |  '
             'Bootstrap: 500 (weights re-estimated)  |  RMST \u03c4: 6, 12, 24, 36 mo',
             ha='center', va='center', fontsize=7.4,
             color=GRAY_MED, style='italic', linespacing=1.6)

    fig.suptitle(f'Clone-Censor-Weight Process \u2014 {d.label}',
                 fontsize=11.5, fontweight='bold', y=1.00)
    save_fig(fig, d.out_dir, 'eFig_Quality_02_CCW')
def plot_fig03_love_plot(d: CohortData):
    """Love plot: |SMD| before vs after IPTW for all PS covariates."""
    smd = d.smd.copy()
    smd['SMD_unadjusted'] = pd.to_numeric(smd['SMD_unadjusted'], errors='coerce')
    smd['SMD_after_IPTW'] = pd.to_numeric(smd['SMD_after_IPTW'], errors='coerce')
    # drop variables that are all-zero (constant covariates from PSM matching)
    keep = ~((smd['SMD_unadjusted'].abs() < 1e-9) &
             (smd['SMD_after_IPTW'].abs() < 1e-9))
    smd = smd[keep].copy()
    smd['abs_before'] = smd['SMD_unadjusted'].abs()
    smd['abs_after']  = smd['SMD_after_IPTW'].abs()

    # Pretty variable labels
    label_map = {
        'age': 'Age (yr)', 'sex_binary': 'Male sex',
        'alt': 'ALT', 'ast': 'AST', 'tbil': 'Total bilirubin',
        'alb': 'Albumin', 'inr': 'INR', 'plt': 'Platelet',
        'creatinine': 'Creatinine', 'tumor_max_diameter_cm': 'Max tumour size',
        'tumor_large': 'Tumour > 10 cm', 'tumor_count_enc': 'Tumour count',
        'pvtt_grade': 'PVTT grade', 'pvtt_advanced': 'PVTT Vp3/4',
        'hvtt_binary': 'HVTT', 'ivc_ra_binary': 'IVC/RA thrombus',
        'metastasis_binary': 'Extrahepatic mets',
        'lymph_node_meta_binary': 'Lymph node mets',
        'ascites_score_enc': 'Ascites score',
        'log_afp_bl': 'log(AFP+1)', 'afp_high': 'AFP > 400',
        'log_pivka_bl': 'log(PIVKA+1)', 'pivka_high': 'PIVKA > 8000',
        'albi_bl': 'ALBI score', 'albi_grade_enc': 'ALBI grade',
        'neut_bl': 'Neutrophils', 'lymph_bl': 'Lymphocytes',
        'mono_bl': 'Monocytes', 'nlr_bl': 'NLR', 'plr_bl': 'PLR',
        'piv_bl': 'PIV', 'sii_bl': 'SII',
    }
    smd['display'] = smd['variable'].map(label_map).fillna(smd['variable'])

    # Sort by |SMD| BEFORE descending so worst imbalance is at top
    smd = smd.sort_values('abs_before', ascending=True).reset_index(drop=True)
    n_var = len(smd)

    fig, ax = plt.subplots(figsize=(5.6, max(4.0, 0.20 * n_var + 1.2)))

    y_pos = np.arange(n_var)
    # Before: open grey circle
    ax.scatter(smd['abs_before'], y_pos, s=42,
               facecolors='white', edgecolors=GRAY_LIGHT, linewidths=1.2,
               label='Unadjusted', zorder=3)
    # After: filled red-orange diamond
    ax.scatter(smd['abs_after'], y_pos, s=42,
               color=COLOR_DYN, marker='D',
               edgecolors='white', linewidths=0.6,
               label='After IPTW', zorder=4)
    # Connecting lines
    for i in range(n_var):
        ax.plot([smd['abs_before'].iat[i], smd['abs_after'].iat[i]],
                [y_pos[i]] * 2, color=GRAY_VLIGHT, lw=0.7, zorder=2)

    # Reference lines
    for thresh, ls, txt in [(0.10, '--', '|SMD|=0.10'), (0.25, ':', '|SMD|=0.25')]:
        ax.axvline(thresh, color=GRAY_MED, ls=ls, lw=0.7, zorder=1)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(smd['display'], fontsize=7.5)
    ax.set_xlabel('Absolute Standardized Mean Difference (|SMD|)')
    xmax = max(0.55, smd['abs_before'].max() * 1.15)
    ax.set_xlim(0, xmax)
    ax.set_ylim(-0.7, n_var - 0.3)

    # Annotations of |SMD|>0.1 counts
    n_bad_before = int((smd['abs_before'] > 0.1).sum())
    n_bad_after  = int((smd['abs_after']  > 0.1).sum())
    txt = (f'|SMD| > 0.10:\n'
           f'  before IPTW: {n_bad_before}/{n_var}\n'
           f'  after  IPTW: {n_bad_after}/{n_var}')
    ax.text(0.97, 0.04, txt, transform=ax.transAxes, fontsize=7.5,
            ha='right', va='bottom', bbox=STATS_BOX)

    ax.legend(loc='lower right', fontsize=8, frameon=False,
              bbox_to_anchor=(0.97, 0.30))
    ax.set_title(f'Covariate Balance Before vs After IPTW \u2014 {d.label}',
                 fontsize=10.5, fontweight='bold', pad=8)
    save_fig(fig, d.out_dir, 'eFig_Quality_03_LovePlot')


def plot_fig03b_baseline_dist(d: CohortData):
    """Baseline distribution of key continuous covariates by treatment received,
    contrasting unweighted vs IPTW-weighted distributions (Item 9).

    Demonstrates that IPTW shifts the distribution shape — not just SMD — toward
    overlap, complementing the Love plot.
    """
    bl_path = BASELINE_CSV
    if not os.path.exists(bl_path):
        return
    if d.pway.empty:
        print('  [SKIP] eFig_Quality_03b — pathway_classification_table.csv missing')
        return
    bl_full = pd.read_csv(bl_path)
    bl_full['patient_id'] = bl_full['patient_id'].astype(str).str.strip()
    cl = d.clone[['patient_id', 'sw_iptw']].drop_duplicates('patient_id').copy()
    cl['patient_id'] = cl['patient_id'].astype(str).str.strip()
    pw = d.pway[['patient_id', 'actual_day']].copy()
    pw['patient_id'] = pw['patient_id'].astype(str).str.strip()
    pw['actual_day'] = pd.to_numeric(pw['actual_day'], errors='coerce')
    pw['treated'] = (pw['actual_day'] < 9999).astype(int)

    df = bl_full.merge(cl, on='patient_id', how='inner').merge(
        pw[['patient_id', 'treated']], on='patient_id', how='left')
    df = df.dropna(subset=['treated', 'sw_iptw'])
    if df.empty or df['treated'].nunique() < 2:
        return

    # 6 clinically meaningful covariates that span LFT, tumor burden, and inflammation
    panel_specs = [
        ('age',                   'Age (years)',            None),
        ('tumor_max_diameter_cm', 'Max tumour size (cm)',   None),
        ('alb',                   'Albumin (g/L)',          None),
        ('afp',                   'log(AFP+1)',             'log1p'),
        ('plr',                   'log(PLR+1)',             'log1p'),
        ('nlr',                   'log(NLR+1)',             'log1p'),
    ]
    panel_specs = [(c, lab, tx) for c, lab, tx in panel_specs if c in df.columns]
    if len(panel_specs) < 4:
        return

    fig, axes = plt.subplots(2, 3, figsize=(8.6, 5.2))
    axes = axes.ravel()
    for ax_idx, (col, lab, tx) in enumerate(panel_specs):
        ax = axes[ax_idx]
        sub = df[['treated', 'sw_iptw', col]].copy()
        sub[col] = pd.to_numeric(sub[col], errors='coerce')
        sub = sub.dropna(subset=[col])
        if tx == 'log1p':
            sub[col] = np.log1p(np.maximum(sub[col].values, 0))
        x_t = sub.loc[sub['treated'] == 1, col].values
        x_c = sub.loc[sub['treated'] == 0, col].values
        w_t = sub.loc[sub['treated'] == 1, 'sw_iptw'].values
        w_c = sub.loc[sub['treated'] == 0, 'sw_iptw'].values
        if len(x_t) < 5 or len(x_c) < 5:
            ax.text(0.5, 0.5, 'insufficient data', ha='center', va='center',
                    transform=ax.transAxes, color=GRAY_MED)
            ax.set_title(lab, fontsize=9.0, pad=4)
            continue
        try:
            from scipy.stats import gaussian_kde
            x_grid = np.linspace(min(x_t.min(), x_c.min()),
                                 max(x_t.max(), x_c.max()), 200)
            # Unweighted KDE
            kt_u = gaussian_kde(x_t, bw_method=0.35)
            kc_u = gaussian_kde(x_c, bw_method=0.35)
            ax.plot(x_grid, kt_u(x_grid), color=COLOR_DYN, lw=1.0, ls=':',
                    label=f'Treated (unweighted, n={len(x_t):,})')
            ax.plot(x_grid, kc_u(x_grid), color=COLOR_EARLY, lw=1.0, ls=':',
                    label=f'Untreated (unweighted, n={len(x_c):,})')
            # Weighted KDE
            kt_w = gaussian_kde(x_t, bw_method=0.35, weights=w_t)
            kc_w = gaussian_kde(x_c, bw_method=0.35, weights=w_c)
            ax.plot(x_grid, kt_w(x_grid), color=COLOR_DYN, lw=1.7,
                    label='Treated (IPTW)')
            ax.plot(x_grid, kc_w(x_grid), color=COLOR_EARLY, lw=1.7,
                    label='Untreated (IPTW)')
        except Exception:
            ax.hist(x_t, bins=30, alpha=0.45, color=COLOR_DYN, density=True)
            ax.hist(x_c, bins=30, alpha=0.45, color=COLOR_EARLY, density=True)
        ax.set_title(lab, fontsize=9.0, pad=4)
        ax.set_ylabel('Density', fontsize=8)
        ax.tick_params(labelsize=7.5)

    # Single legend at top
    handles = [
        plt.Line2D([0], [0], color=COLOR_DYN,   lw=1.0, ls=':', label='Treated · unweighted'),
        plt.Line2D([0], [0], color=COLOR_DYN,   lw=1.7,          label='Treated · IPTW'),
        plt.Line2D([0], [0], color=COLOR_EARLY, lw=1.0, ls=':', label='Untreated · unweighted'),
        plt.Line2D([0], [0], color=COLOR_EARLY, lw=1.7,          label='Untreated · IPTW'),
    ]
    fig.legend(handles=handles, loc='upper center', ncol=4,
               bbox_to_anchor=(0.5, 1.01), frameon=False, fontsize=8)
    fig.suptitle(f'Baseline Distribution by Treatment Received '
                 f'— Unweighted vs IPTW — {d.label}',
                 fontsize=10.5, fontweight='bold', y=1.06)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    save_fig(fig, d.out_dir, 'eFig_Quality_03b_BaselineDist')


def _recover_ps(d: CohortData) -> Optional[pd.DataFrame]:
    """Back-calculate per-patient propensity score from stabilised IPTW.

    R formulas:
      treated:  sw_iptw = p_t / ps_clip   ->  ps = p_t / sw_iptw
      control:  sw_iptw = (1-p_t) / (1-ps_clip) -> ps = 1 - (1-p_t)/sw_iptw
    """
    cl = d.clone[['patient_id', 'sw_iptw']].drop_duplicates('patient_id').copy()
    if d.pway.empty:
        if d.adher.empty or 'treatment_added' not in d.adher.columns:
            return None
        pw = d.adher[['patient_id', 'treatment_added']].drop_duplicates('patient_id').rename(
            columns={'treatment_added': 'treated'})
    else:
        pw = d.pway[['patient_id', 'actual_day']].copy()
        pw['actual_day'] = pd.to_numeric(pw['actual_day'], errors='coerce')
        pw['treated'] = (pw['actual_day'] < 9999).astype(int)
    df = cl.merge(pw[['patient_id', 'treated']], on='patient_id', how='left')
    df = df.dropna(subset=['treated', 'sw_iptw'])
    if df.empty:
        return None
    p_t = pw['treated'].mean() if d.pway.empty else df['treated'].mean()
    df['ps'] = np.where(df['treated'] == 1,
                        p_t / df['sw_iptw'],
                        1.0 - (1.0 - p_t) / df['sw_iptw'])
    df['ps'] = df['ps'].clip(0.001, 0.999)
    return df


def plot_fig04_ps_overlap(d: CohortData):
    """PS density + mirror histogram + IPTW weight overlap diagnostics."""
    ps_df = _recover_ps(d)
    if ps_df is None or ps_df['treated'].nunique() < 2:
        # Both arms identical; cannot show overlap
        fig, ax = plt.subplots(figsize=(5.5, 3.0))
        ax.text(0.5, 0.5,
                'Propensity-score overlap cannot be visualised:\n'
                'all patients in this cohort received the same baseline treatment.',
                ha='center', va='center', fontsize=9, color=GRAY_MED,
                transform=ax.transAxes)
        ax.axis('off')
        save_fig(fig, d.out_dir, 'eFig_Quality_04_PSOverlap')
        return

    p_t = (d.adher.drop_duplicates('patient_id')['treatment_added'].mean()
           if d.pway.empty and 'treatment_added' in d.adher.columns else ps_df['treated'].mean())
    ps_t = ps_df.loc[ps_df['treated'] == 1, 'ps'].values
    ps_c = ps_df.loc[ps_df['treated'] == 0, 'ps'].values

    fig = plt.figure(figsize=(7.6, 4.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.95], wspace=0.40)

    # ── A: density curves ──
    ax = fig.add_subplot(gs[0])
    panel_label(ax, 'A')
    bins = np.linspace(0, 1, 41)
    if len(ps_t) > 1:
        ax.hist(ps_t, bins=bins, density=True, alpha=0.45,
                color=COLOR_DYN, edgecolor='white', linewidth=0.3,
                label=f'Received {PS_RX.get(d.cohort, d.early_rx)} (n={len(ps_t):,})')
    if len(ps_c) > 1:
        ax.hist(ps_c, bins=bins, density=True, alpha=0.45,
                color=COLOR_EARLY, edgecolor='white', linewidth=0.3,
                label=f'No {PS_RX.get(d.cohort, d.early_rx)} (n={len(ps_c):,})')
    # KDE overlay
    try:
        from scipy.stats import gaussian_kde
        x_grid = np.linspace(0, 1, 200)
        if len(ps_t) > 5:
            kt = gaussian_kde(ps_t, bw_method=0.30)
            ax.plot(x_grid, kt(x_grid), color=COLOR_DYN, lw=1.4)
        if len(ps_c) > 5:
            kc = gaussian_kde(ps_c, bw_method=0.30)
            ax.plot(x_grid, kc(x_grid), color=COLOR_EARLY, lw=1.4)
    except Exception:
        pass
    # Truncation lines
    for x in (0.05, 0.95):
        ax.axvline(x, color=GRAY_MED, ls=':', lw=0.7)
    ax.set_xlabel('Propensity score (PS)')
    ax.set_ylabel('Density')
    ax.set_xlim(0, 1)
    # Headroom for legend + clip labels
    y_top_curr = ax.get_ylim()[1]
    ax.set_ylim(0, y_top_curr * 1.30)
    y_top = ax.get_ylim()[1]
    ax.text(0.05, y_top * 0.99, 'clip 5%',
            fontsize=6.8, color=GRAY_MED, va='top', ha='left')
    ax.text(0.95, y_top * 0.99, 'clip 95%',
            fontsize=6.8, color=GRAY_MED, va='top', ha='right')
    ax.legend(loc='upper left', fontsize=7.0, frameon=False,
              bbox_to_anchor=(0.02, 0.92))
    ax.set_title('PS density by group', fontsize=9.5, pad=6)

    # ── B: mirror histogram ──
    ax2 = fig.add_subplot(gs[1])
    panel_label(ax2, 'B')
    ax2.hist(ps_t, bins=bins, color=COLOR_DYN, alpha=0.85,
             edgecolor='white', linewidth=0.3)
    counts_c, _ = np.histogram(ps_c, bins=bins)
    centers = (bins[:-1] + bins[1:]) / 2
    width = bins[1] - bins[0]
    ax2.bar(centers, -counts_c, width=width, color=COLOR_EARLY, alpha=0.85,
            edgecolor='white', linewidth=0.3)
    ax2.axhline(0, color=GRAY_DARK, lw=0.8)
    ymax = max(np.histogram(ps_t, bins=bins)[0].max() if len(ps_t) else 0,
               counts_c.max() if len(counts_c) else 0)
    ax2.set_ylim(-1.15 * ymax, 1.15 * ymax)
    ax2.set_xlim(0, 1)
    ax2.set_xlabel('Propensity score (PS)')
    ax2.set_ylabel('Count\n(treated above / control below)')
    ax2.set_title('Mirror histogram', fontsize=9.5, pad=6)
    ax2.text(0.02, 0.96, f'P(treat) = {p_t:.2f}',
             transform=ax2.transAxes, fontsize=7.5, va='top',
             bbox=STATS_BOX)

    # ── C: IPTW weight distribution ──
    ax3 = fig.add_subplot(gs[2])
    panel_label(ax3, 'C')
    w_t = ps_df.loc[ps_df['treated'] == 1, 'sw_iptw'].values
    w_c = ps_df.loc[ps_df['treated'] == 0, 'sw_iptw'].values
    if len(w_t) > 1:
        ax3.hist(w_t, bins=40, alpha=0.55, color=COLOR_DYN,
                 edgecolor='white', linewidth=0.3,
                 label=f'Received {PS_RX.get(d.cohort, d.early_rx)}')
    if len(w_c) > 1:
        ax3.hist(w_c, bins=40, alpha=0.55, color=COLOR_EARLY,
                 edgecolor='white', linewidth=0.3,
                 label=f'No {PS_RX.get(d.cohort, d.early_rx)}')
    ax3.axvline(1.0, color=GRAY_MED, ls='--', lw=0.7)
    ax3.set_xlabel('Stabilised IPTW weight (sw_iptw)')
    ax3.set_ylabel('Frequency')
    ax3.set_title('IPTW weight distribution', fontsize=9.5, pad=6)
    sw_mean_t = float(w_t.mean()) if len(w_t) else np.nan
    sw_mean_c = float(w_c.mean()) if len(w_c) else np.nan
    sw_max = max(np.nanmax(w_t) if len(w_t) else 1,
                 np.nanmax(w_c) if len(w_c) else 1)
    # Place legend top-left, stats box bottom-right (no overlap)
    ax3.legend(loc='upper left', fontsize=7.0, frameon=False,
               bbox_to_anchor=(0.02, 0.97))
    ax3.text(0.97, 0.40,
             f'mean(sw)\n  treat = {sw_mean_t:.2f}\n  ctrl = {sw_mean_c:.2f}\n'
             f'max = {sw_max:.2f}',
             transform=ax3.transAxes, fontsize=6.8, va='top', ha='right',
             bbox=STATS_BOX)

    fig.suptitle(f'Propensity-Score Positivity & IPTW Diagnostics \u2014 {d.label}',
                 fontsize=11, fontweight='bold', y=1.02)
    save_fig(fig, d.out_dir, 'eFig_Quality_04_PSOverlap')
def plot_fig05_ipcw_diagnostics(d: CohortData):
    """4-panel IPCW diagnostics: weight quantiles, time-varying ESS,
    cumulative censoring, red-flag dashboard."""
    fig = plt.figure(figsize=(7.6, 6.0))
    gs = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.32)

    # ── A: Weight quantile plot ──
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, 'A')
    qcols = ['p01', 'p05', 'p25', 'p50', 'p75', 'p95', 'p99', 'p995']
    qlabs = ['1%', '5%', '25%', '50%', '75%', '95%', '99%', '99.5%']
    if not d.ipcw_q.empty:
        for arm_name, color, label in [
            ('dynamic',    COLOR_DYN,   d.dyn_label),
            ('early_combo', COLOR_EARLY, d.early_label),
        ]:
            row = d.ipcw_q[d.ipcw_q['arm'] == arm_name]
            if row.empty: continue
            vals = [float(row[c].iloc[0]) for c in qcols]
            ax.plot(range(len(qcols)), vals, marker='o', color=color,
                    linewidth=1.6, label=label, markersize=5)
        ax.axhline(1.0, color=GRAY_MED, ls='--', lw=0.7,
                   label='Reference (sw = 1)')
        ax.set_xticks(range(len(qcols)))
        ax.set_xticklabels(qlabs, fontsize=7.5)
        ax.set_xlabel('Weight percentile')
        ax.set_ylabel('Stabilised IPCW weight')
        ax.legend(fontsize=7.5, frameon=False, loc='upper left')
    else:
        ax.text(0.5, 0.5, 'IPCW quantile data unavailable',
                ha='center', va='center', transform=ax.transAxes, color=GRAY_MED)
    ax.set_title('IPCW weight percentile profile', fontsize=9.5, pad=6)

    # ── B: Time-varying ESS ──
    ax2 = fig.add_subplot(gs[0, 1])
    panel_label(ax2, 'B')
    if not d.ipcw_ess_t.empty:
        for arm_name, color, label in [
            ('dynamic',    COLOR_DYN,   d.dyn_label),
            ('early_combo', COLOR_EARLY, d.early_label),
        ]:
            sub = d.ipcw_ess_t[d.ipcw_ess_t['arm'] == arm_name].sort_values('t')
            if sub.empty: continue
            ax2.plot(sub['t'], sub['ESS_ratio_at_t'], marker='o', ms=3,
                     color=color, lw=1.6, label=label)
        ax2.axhline(0.5, color=GRAY_MED, ls=':', lw=0.7)
        ax2.text(ax2.get_xlim()[1] * 0.98, 0.51, 'ESS ratio = 0.5 floor',
                 ha='right', va='bottom', fontsize=6.8, color=GRAY_MED)
        ax2.set_ylim(0, 1.05)
        ax2.set_xlabel('Time (months)')
        ax2.set_ylabel('ESS ratio (ESS / N at risk)')
        ax2.legend(fontsize=7.5, frameon=False, loc='lower right')
    else:
        ax2.text(0.5, 0.5, 'time-varying ESS unavailable',
                 ha='center', va='center', transform=ax2.transAxes, color=GRAY_MED)
    ax2.set_title('Time-varying effective sample size', fontsize=9.5, pad=6)

    # ── C: Cumulative censoring ──
    ax3 = fig.add_subplot(gs[1, 0])
    panel_label(ax3, 'C')
    if not d.ipcw_cens_t.empty:
        for arm_name, color, label in [
            ('dynamic',    COLOR_DYN,   d.dyn_label),
            ('early_combo', COLOR_EARLY, d.early_label),
        ]:
            sub = d.ipcw_cens_t[d.ipcw_cens_t['arm'] == arm_name].sort_values('t')
            if sub.empty: continue
            ax3.plot(sub['t'], sub['cum_cens_prop'] * 100, drawstyle='steps-post',
                     color=color, lw=1.7, label=label)
        ax3.set_xlabel('Time (months)')
        ax3.set_ylabel('Cumulative artificial censoring (%)')
        ax3.set_ylim(0, 100)
        ax3.legend(fontsize=7.5, frameon=False, loc='lower right')
    else:
        ax3.text(0.5, 0.5, 'censoring curve data unavailable',
                 ha='center', va='center', transform=ax3.transAxes, color=GRAY_MED)
    ax3.set_title('Cumulative artificial censoring', fontsize=9.5, pad=6)

    # ── D: Diagnostic dashboard / red-flag panel ──
    # Use 100-unit canvas for fine-grained placement
    ax4 = fig.add_subplot(gs[1, 1])
    panel_label(ax4, 'D')
    ax4.axis('off')
    ax4.set_xlim(0, 100)
    ax4.set_ylim(0, 100)
    # Soft outer frame so the red-flag block visually belongs to Panel D
    # (previously the cards looked like the entire panel, leaving the red-flag
    # check text floating with no visible boundary).
    ax4.add_patch(Rectangle((2, 2), 96, 95,
                             facecolor='none', edgecolor=GRAY_VLIGHT,
                             linewidth=0.6, zorder=0))
    ax4.text(50, 92, 'IPCW diagnostic dashboard',
             ha='center', fontsize=9.5, fontweight='bold', color=GRAY_DARK)
    arms = []
    if not d.ipcw_diag.empty:
        for arm_name in ['dynamic', 'early_combo']:
            r = d.ipcw_diag[d.ipcw_diag['arm'] == arm_name]
            if r.empty: continue
            arms.append((arm_name, r.iloc[0]))

    # Per-arm cards stacked vertically. Heights tightened so the red-flag
    # block below sits comfortably inside the outer frame.
    card_h, card_gap = 19, 3
    card_y_top = [86, 86 - 19 - 3]
    metric_specs = [
        ('mean(w)', lambda r: f"{float(r['mean_w']):.2f}"),
        ('CV',      lambda r: f"{float(r['cv']):.2f}"),
        ('ESS',     lambda r: f"{float(r['ESS']):.0f}"),
        ('ESS/N',   lambda r: f"{float(r['ESS_ratio']):.2f}"),
    ]
    metric_x = [10, 32, 54, 76]
    for idx, (arm_name, r) in enumerate(arms):
        y0 = card_y_top[idx]
        col_a = COLOR_DYN if arm_name == 'dynamic' else COLOR_EARLY
        lbl_a = d.dyn_label if arm_name == 'dynamic' else d.early_label
        ax4.add_patch(Rectangle((4, y0 - card_h), 92, card_h,
                                 facecolor='#F8F9FB', edgecolor=col_a,
                                 linewidth=0.8, zorder=1))
        ax4.text(7, y0 - 4, lbl_a, fontsize=8.4, color=col_a,
                 fontweight='bold', va='center')
        status = str(r['ESS_status'])
        badge_color = '#2E7D32' if status == 'good' else (
            '#E67E22' if status == 'acceptable' else '#C62828')
        ax4.text(93, y0 - 4, status, fontsize=8.0, color=badge_color,
                 fontweight='bold', ha='right', va='center')
        for (lab, fmt), xp in zip(metric_specs, metric_x):
            ax4.text(xp, y0 - 10, lab,
                     fontsize=7.0, color=GRAY_MED, ha='left', va='center')
            ax4.text(xp, y0 - 15, fmt(r),
                     fontsize=8.4, color=GRAY_DARK, ha='left', va='center',
                     fontweight='bold')

    # Red-flag block \u2014 sits below the cards but inside the same outer frame
    # so it reads as part of Panel D rather than overflow.
    flag_top = card_y_top[1] - card_h - 6
    ax4.text(6, flag_top, 'Auto red-flag check',
             fontweight='bold', fontsize=8.5, color=GRAY_DARK, va='center')
    ax4.plot([6, 94], [flag_top - 3, flag_top - 3],
             color=GRAY_DARK, lw=0.8)
    if not d.ipcw_red.empty:
        import textwrap as _tw5
        line_y = flag_top - 8
        for _, row in d.ipcw_red.iterrows():
            arm = row['arm']
            n_flags = int(row['n_flags'])
            flags_txt = str(row['flags']) if pd.notna(row['flags']) else 'None'
            label = d.dyn_label if arm == 'dynamic' else d.early_label
            if n_flags == 0:
                ax4.text(6, line_y, f'\u2713 {label}: clean',
                         fontsize=7.6, color='#117864', va='top')
                line_y -= 6
            else:
                wrapped = _tw5.fill(f'\u26A0  {label}: {flags_txt}',
                                    width=52, subsequent_indent='   ')
                ax4.text(6, line_y, wrapped,
                         fontsize=7.0, color='#922B21',
                         va='top', linespacing=1.35)
                line_y -= 5.5 * (1 + wrapped.count('\n'))

    fig.suptitle(f'IPCW Weight Diagnostics \u2014 {d.label}',
                 fontsize=11, fontweight='bold', y=1.00)
    save_fig(fig, d.out_dir, 'eFig_Quality_05_IPCW')
def _weighted_km(times, events, weights, t_grid):
    """Weighted Kaplan-Meier evaluated on a fixed time grid (step function)."""
    df = pd.DataFrame({'T': times, 'E': events, 'W': weights})
    df = df[(df['T'] > 0) & np.isfinite(df['W'])].sort_values('T')
    surv = 1.0
    at_risk_w = df['W'].sum()
    times_uniq = np.array(sorted(df['T'].unique()))
    s_seq = []
    t_seq = []
    cur_t = 0.0
    cur_s = 1.0
    for ti in times_uniq:
        m = df['T'] == ti
        d_w = df.loc[m & (df['E'] == 1), 'W'].sum()
        n_w = df.loc[m, 'W'].sum()
        if at_risk_w > 0:
            surv *= (1.0 - d_w / at_risk_w)
        at_risk_w -= n_w
        cur_s = surv
        t_seq.append(ti); s_seq.append(cur_s)
    if not t_seq:
        return np.full_like(t_grid, 1.0, dtype=float)
    t_arr = np.array([0.0] + t_seq)
    s_arr = np.array([1.0] + s_seq)
    # Step function lookup: S(t) = last s where t_arr <= t
    out = np.empty_like(t_grid, dtype=float)
    for i, tg in enumerate(t_grid):
        idx = np.searchsorted(t_arr, tg, side='right') - 1
        out[i] = s_arr[max(idx, 0)]
    return out


def plot_fig06_ph_timevarying(d: CohortData):
    """PH diagnostics + time-varying HR analysis (4 panels)."""
    from lifelines import CoxPHFitter
    from lifelines.statistics import proportional_hazard_test

    df = d.clone[['patient_id', 'arm', 'os_m', 'event', 'sw']].copy()
    df = df[df['os_m'] > 0].dropna(subset=['os_m', 'event', 'sw'])
    df['A'] = (df['arm'] == 'dynamic').astype(int)
    # Time-varying IPCW: weights live on (start, stop] rows, so panels A, C and D are
    # read from 08_tte_ph_panels.R output (same coxph/survfit model as the engine).
    _tv = lambda n: os.path.join(d.out_dir, n)
    TV = os.path.exists(_tv('R_tv_ph_schoenfeld.csv'))

    fig = plt.figure(figsize=(7.6, 7.0))
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.30)

    # ── A: Scaled Schoenfeld residuals ──
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, 'A')
    cph = CoxPHFitter()
    fit_df = df[['os_m', 'event', 'A']].copy()
    fit_df['weights'] = df['sw'].values
    try:
        if TV:
            _s = pd.read_csv(_tv('R_tv_ph_schoenfeld.csv'))
            sch_t = _s['time'].values; sch_v = _s['resid'].values
        else:
            cph.fit(fit_df, duration_col='os_m', event_col='event',
                    weights_col='weights', robust=True, show_progress=False)
            sch = cph.compute_residuals(fit_df, kind='scaled_schoenfeld')
            # `sch.index` from lifelines is in transformed (rank-like) units when
            # the model has weights. Re-anchor to the actual event months by
            # mapping the sorted index → sorted observed event times.
            ev_months = np.sort(df.loc[df['event'] == 1, 'os_m'].values)
            sch_t_raw = np.asarray(sch.index, dtype=float)
            sch_v = sch['A'].values
            # Map raw index (whatever the unit) to event-time months by rank
            order_raw = np.argsort(sch_t_raw)
            ranks = np.empty_like(order_raw)
            ranks[order_raw] = np.arange(len(order_raw))
            if len(ev_months) >= len(sch_t_raw):
                sch_t = ev_months[ranks]
            else:
                # Fallback: stretch ev_months to match length
                sch_t = np.interp(ranks,
                                  np.linspace(0, len(ranks) - 1, len(ev_months)),
                                  ev_months)

        ax.scatter(sch_t, sch_v, s=8, color=GRAY_LIGHT, alpha=0.55,
                   edgecolors='none', label='Scaled Schoenfeld')
        order = np.argsort(sch_t)
        x_sort = sch_t[order]; y_sort = sch_v[order]
        if len(x_sort) > 30:
            window = max(15, len(x_sort) // 8)
            kernel = np.ones(window) / window
            y_smooth = np.convolve(y_sort, kernel, mode='same')
            ax.plot(x_sort, y_smooth, color=COLOR_DYN, lw=1.7,
                    label='Running mean')
        ax.axhline(0, color=GRAY_MED, ls='--', lw=0.7)
        # Clamp x-axis to actual follow-up window (avoid the rank-time blowout)
        x_hi = float(np.nanpercentile(df['os_m'].values, 99.5))
        ax.set_xlim(0, max(x_hi, 36))
        ax.set_xlabel('Time (months)')
        ax.set_ylabel('Scaled Schoenfeld residual\n(arm coefficient)')
        # PH test annotation
        try:
            ph = proportional_hazard_test(cph, fit_df,
                                          time_transform='km')
            ph_p_calc = ph.summary['p'].iloc[0]
        except Exception:
            ph_p_calc = d.ph_p
        msg = (f'cox.zph (R): {fmt_p(d.ph_p)}' if TV else
               f'cox.zph (R): {fmt_p(d.ph_p)}\n'
               f'lifelines: {fmt_p(ph_p_calc)}')
        box_style = WARN_BOX if d.ph_violated else OK_BOX
        ax.text(0.97, 0.95, msg, transform=ax.transAxes,
                ha='right', va='top', fontsize=7.5, bbox=box_style)
        ax.legend(loc='lower right', fontsize=7.5, frameon=False)
    except Exception as e:
        ax.text(0.5, 0.5, f'Cox fit failed: {e}',
                ha='center', va='center', transform=ax.transAxes)
    ax.set_title('Scaled Schoenfeld residuals', fontsize=9.5, pad=6)

    # ── B: log(-log S(t)) vs log t ──
    ax2 = fig.add_subplot(gs[0, 1])
    panel_label(ax2, 'B')
    for src, color, label in [
        (d.km_dyn,   COLOR_DYN,   d.dyn_label),
        (d.km_early, COLOR_EARLY, d.early_label),
    ]:
        if src.empty: continue
        t = src['time'].values; s = src['surv'].values
        keep = (t > 0) & (s > 0) & (s < 1)
        if keep.sum() < 5: continue
        ax2.plot(np.log(t[keep]), np.log(-np.log(s[keep])),
                 drawstyle='steps-post', color=color, lw=1.6, label=label)
    ax2.set_xlabel('log( time in months )')
    ax2.set_ylabel('log( - log S(t) )')
    ax2.legend(fontsize=7.5, frameon=False, loc='lower right')
    ax2.text(0.04, 0.96,
             'Parallel lines \u2192 PH holds.\n'
             'Diverging lines \u2192 PH violated.',
             transform=ax2.transAxes, fontsize=7.5, va='top',
             color=GRAY_MED, style='italic')
    ax2.set_title('Complementary log-log plot', fontsize=9.5, pad=6)

    # ── C: Piecewise (time-segmented) HR ──
    ax3 = fig.add_subplot(gs[1, 0])
    panel_label(ax3, 'C')
    segments = [(0, 6), (6, 12), (12, 24), (24, 36)]
    seg_hr, seg_lo, seg_hi, seg_lab = [], [], [], []
    if TV:
        for _, r in pd.read_csv(_tv('R_tv_ph_segments.csv')).iterrows():
            seg_hr.append(float(r['HR'])); seg_lo.append(float(r['HR_lo'])); seg_hi.append(float(r['HR_hi']))
            seg_lab.append(f"{int(r['lo'])}\u2013{int(r['hi'])} m\n" +
                           (f"(events={int(r['events'])})" if pd.notna(r['HR']) else '(n events <5)'))
    for lo, hi in ([] if TV else segments):
        seg_df = df.copy()
        # Censor at hi; consider only follow-up up to hi
        seg_df['_t'] = np.minimum(seg_df['os_m'], hi)
        seg_df['_e'] = np.where(seg_df['os_m'] <= hi,
                                seg_df['event'].values, 0).astype(int)
        # Restrict to those still at risk at lo (T > lo) and shift to lo
        seg_df = seg_df[seg_df['os_m'] > lo].copy()
        seg_df['_t'] = seg_df['_t'] - lo
        seg_df = seg_df[seg_df['_t'] > 0]
        if len(seg_df) < 30 or seg_df['_e'].sum() < 5:
            seg_hr.append(np.nan); seg_lo.append(np.nan); seg_hi.append(np.nan)
            seg_lab.append(f'{lo}\u2013{hi} m\n(n events <5)'); continue
        try:
            cph2 = CoxPHFitter()
            tmp = seg_df[['_t', '_e', 'A']].copy()
            tmp['weights'] = seg_df['sw'].values
            cph2.fit(tmp, duration_col='_t', event_col='_e',
                     weights_col='weights', robust=True, show_progress=False)
            row = cph2.summary.loc['A']
            seg_hr.append(float(row['exp(coef)']))
            seg_lo.append(float(row['exp(coef) lower 95%']))
            seg_hi.append(float(row['exp(coef) upper 95%']))
            ev_seg = int(seg_df['_e'].sum())
            seg_lab.append(f'{lo}\u2013{hi} m\n(events={ev_seg})')
        except Exception:
            seg_hr.append(np.nan); seg_lo.append(np.nan); seg_hi.append(np.nan)
            seg_lab.append(f'{lo}\u2013{hi} m\n(fit failed)')

    y_pos = np.arange(len(segments))[::-1]
    for i, (yi, hr, lo_v, hi_v) in enumerate(zip(y_pos, seg_hr, seg_lo, seg_hi)):
        if np.isnan(hr): continue
        col = COLOR_DYN if hr < 1 else COLOR_EARLY
        ax3.plot([lo_v, hi_v], [yi, yi], color=col, lw=2.0,
                 solid_capstyle='round', zorder=3)
        ax3.scatter([hr], [yi], marker='D', s=60, color=col,
                    edgecolors='white', linewidths=0.6, zorder=4)
        ax3.text(max(hi_v + 0.05, 1.5), yi,
                 f'  {hr:.2f} ({lo_v:.2f}\u2013{hi_v:.2f})',
                 va='center', fontsize=7.8, color=GRAY_DARK)
    # Overall HR for reference
    ax3.scatter([d.hr], [-0.7], marker='o', s=46, color=GRAY_DARK, zorder=4)
    ax3.plot([d.hr_lo, d.hr_hi], [-0.7, -0.7], color=GRAY_DARK, lw=1.4, zorder=3)
    ax3.text(d.hr_hi + 0.05, -0.7,
             f'  Overall {d.hr:.2f} ({d.hr_lo:.2f}\u2013{d.hr_hi:.2f})',
             va='center', fontsize=7.8, color=GRAY_DARK)
    ax3.axvline(1.0, color=GRAY_MED, ls='--', lw=0.7)
    ax3.set_yticks(np.append(y_pos, -0.7))
    ax3.set_yticklabels(seg_lab + ['Overall'], fontsize=7.5)
    ax3.set_xlabel(f'Hazard ratio ({d.dyn_label} vs {d.early_label})')
    ax3.set_xlim(left=max(0.05, min([x for x in seg_lo if not np.isnan(x)] + [d.hr_lo]) - 0.15),
                 right=max([x for x in seg_hi if not np.isnan(x)] + [d.hr_hi]) * 2.0)
    ax3.set_ylim(-1.4, len(segments) - 0.2)
    ax3.set_title('Time-segmented HR (weighted)', fontsize=9.5, pad=6)

    # ── D: Weighted Delta-S(t) with bootstrap 95% CI ──
    ax4 = fig.add_subplot(gs[1, 1])
    panel_label(ax4, 'D')
    t_grid = np.linspace(0, 36, 73)
    dyn_mask = df['arm'] == 'dynamic'
    ec_mask  = df['arm'] == 'early_combo'
    s_dyn = _weighted_km(df.loc[dyn_mask, 'os_m'].values,
                         df.loc[dyn_mask, 'event'].values,
                         df.loc[dyn_mask, 'sw'].values, t_grid)
    s_ec  = _weighted_km(df.loc[ec_mask, 'os_m'].values,
                         df.loc[ec_mask, 'event'].values,
                         df.loc[ec_mask, 'sw'].values, t_grid)
    delta = s_dyn - s_ec

    # Bootstrap (paired)
    rng = np.random.default_rng(42)
    pids = df['patient_id'].unique()
    B = 200
    deltas_boot = np.zeros((B, len(t_grid)))
    for b in range(B):
        sample = rng.choice(pids, size=len(pids), replace=True)
        mask = df['patient_id'].isin(sample)
        # Resampling per patient: replicate rows according to sampled counts
        counts = pd.Series(sample).value_counts()
        boot_df = df[df['patient_id'].isin(counts.index)].merge(
            counts.rename('cnt'),
            left_on='patient_id', right_index=True, how='left'
        )
        # Each clone-row contributes cnt times effectively via weight multiplier
        boot_df = boot_df.copy()
        boot_df['sw_b'] = boot_df['sw'] * boot_df['cnt']
        s_d_b = _weighted_km(
            boot_df.loc[boot_df['arm'] == 'dynamic', 'os_m'].values,
            boot_df.loc[boot_df['arm'] == 'dynamic', 'event'].values,
            boot_df.loc[boot_df['arm'] == 'dynamic', 'sw_b'].values, t_grid)
        s_e_b = _weighted_km(
            boot_df.loc[boot_df['arm'] == 'early_combo', 'os_m'].values,
            boot_df.loc[boot_df['arm'] == 'early_combo', 'event'].values,
            boot_df.loc[boot_df['arm'] == 'early_combo', 'sw_b'].values, t_grid)
        deltas_boot[b] = s_d_b - s_e_b
    ci_lo = np.percentile(deltas_boot, 2.5, axis=0)
    ci_hi = np.percentile(deltas_boot, 97.5, axis=0)
    if TV:
        _d = pd.read_csv(_tv('R_tv_ph_dS.csv'))
        t_grid = _d['t'].values; delta = _d['delta'].values
        ci_lo = _d['ci_lo'].values; ci_hi = _d['ci_hi'].values

    ax4.plot(t_grid, delta * 100, color=COLOR_DYN, lw=1.8,
             label=f'\u0394 S(t) ({d.dyn_label} \u2212 {d.early_label})')
    ax4.fill_between(t_grid, ci_lo * 100, ci_hi * 100,
                     color=COLOR_DYN, alpha=0.18, lw=0,
                     label='95% bootstrap CI')
    ax4.axhline(0, color=GRAY_MED, ls='--', lw=0.7)
    ax4.set_xlabel('Time (months)')
    ax4.set_ylabel('\u0394 S(t) (% absolute risk diff.)')
    ax4.set_xlim(0, 36)
    ax4.legend(fontsize=7.5, loc='upper left', frameon=False)
    # Highlight the largest separation
    idx_max = int(np.nanargmax(np.abs(delta)))
    ax4.scatter([t_grid[idx_max]], [delta[idx_max] * 100],
                color=COLOR_DYN, s=42, zorder=5, edgecolors='white', linewidths=0.6)
    ax4.text(t_grid[idx_max] + 0.5, delta[idx_max] * 100,
             f'max \u0394 = {delta[idx_max]*100:+.1f}% @ {t_grid[idx_max]:.0f} mo',
             fontsize=7.2, color=COLOR_DYN, va='center')
    ax4.set_title('Weighted survival difference over time',
                  fontsize=9.5, pad=6)

    fig.suptitle(f'PH Diagnostics & Time-Varying HR \u2014 {d.label}',
                 fontsize=11.5, fontweight='bold', y=1.00)
    save_fig(fig, d.out_dir, 'eFig_Quality_06_PH_TimeVaryingHR')
def plot_fig07_trigger_adherence(d: CohortData):
    """Trigger-day distribution + trigger-to-immune delay + adherence cases."""
    if d.both_dynamic:
        return plot_fig07_dual_dynamic(d)
    if not d.adher.empty and 'addon_day' in d.adher.columns:
        return plot_fig07_engine_timing(d)
    if d.pway.empty:
        print('  [SKIP] eFig_Quality_07 — pathway_classification_table.csv missing')
        return
    pw = d.pway.copy()
    for c in ('actual_day', 'trigger_day'):
        if c in pw.columns:
            pw[c] = pd.to_numeric(pw[c], errors='coerce')
    # Compute trigger-to-actual delay (in days)
    pw['trigger_to_actual_days'] = pw['actual_day'] - pw['trigger_day']

    fig = plt.figure(figsize=(8.0, 6.6))
    gs = fig.add_gridspec(2, 2, hspace=0.65, wspace=0.36)

    # ── A: Trigger day distribution (only patients with trigger) ──
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, 'A')
    sub = pw[pw['arm_allegiance'] == 'Adaptive On Demand'].copy()
    trig_days = sub.loc[sub['trigger_day'] < 9999, 'trigger_day'].dropna().values
    if len(trig_days):
        ax.hist(trig_days, bins=30, color=COLOR_DYN, alpha=0.8,
                edgecolor='white', linewidth=0.4)
        med = np.median(trig_days); q25 = np.percentile(trig_days, 25)
        q75 = np.percentile(trig_days, 75)
        ax.axvline(med, color=GRAY_DARK, ls='--', lw=0.8,
                   label=f'median = {med:.0f} d')
        ax.set_xlabel('Trigger day (days from T0)')
        ax.set_ylabel('Number of patients')
        # Legend on the left, stats box on the right \u2014 split so they don't
        # collide in the upper portion of the histogram.
        ax.legend(fontsize=7.5, frameon=False, loc='upper left')
        ax.text(0.97, 0.95,
                f'n triggered = {len(trig_days)}\nIQR = {q25:.0f}\u2013{q75:.0f} d',
                transform=ax.transAxes, fontsize=7.5,
                ha='right', va='top', bbox=STATS_BOX)
    else:
        ax.text(0.5, 0.5, 'No trigger data', ha='center', va='center',
                transform=ax.transAxes, color=GRAY_MED)
    ax.set_title('Trigger-day distribution (Biomarker-guided arm)',
                 fontsize=9.5, pad=6)

    # ── B: Trigger stage breakdown ──
    # `R_trigger_table.csv` ships raw rule combos (e.g. "layer1_cycle3_afp+plr").
    # Aggregate into clinically meaningful buckets here so Panel B is non-empty.
    ax2 = fig.add_subplot(gs[0, 1])
    panel_label(ax2, 'B')
    if not d.trig.empty and 'trigger_stage' in d.trig.columns:
        td = d.trig.copy()

        def _bucket(stage: str) -> str:
            s = str(stage).lower()
            if s == 'never' or s == '' or s == 'nan':
                return 'Never triggered'
            if 'layer2_post_haic' in s:
                return 'Layer 2 (post-HAIC AFP/PIVKA)'
            m = pd.Series([s]).str.extract(r'cycle(\d+)')[0].iloc[0]
            cyc = int(m) if pd.notna(m) else None
            if cyc is None:
                return 'Layer 1 (other)'
            if cyc <= 3:
                return 'Layer 1 (cycle ≤ 3)'
            if cyc <= 5:
                return 'Layer 1 (cycle 4–5)'
            return 'Layer 1 (cycle ≥ 6)'

        td['bucket'] = td['trigger_stage'].apply(_bucket)
        counts = td['bucket'].value_counts()
        # Stable ordering
        order_pref = [
            'Never triggered',
            'Layer 1 (cycle ≤ 3)',
            'Layer 1 (cycle 4–5)',
            'Layer 1 (cycle ≥ 6)',
            'Layer 1 (other)',
            'Layer 2 (post-HAIC AFP/PIVKA)',
        ]
        counts = counts.reindex([k for k in order_pref if k in counts.index])
        counts = counts.sort_values(ascending=True)

        color_map_b = {
            'Never triggered':                GRAY_LIGHT,
            'Layer 1 (cycle ≤ 3)':            COLOR_PURP,
            'Layer 1 (cycle 4–5)':            COLOR_DYN,
            'Layer 1 (cycle ≥ 6)':            COLOR_ORANGE,
            'Layer 1 (other)':                COLOR_GRAY,
            'Layer 2 (post-HAIC AFP/PIVKA)':  COLOR_GREEN,
        }
        col_b = [color_map_b.get(lab, COLOR_GRAY) for lab in counts.index]
        y_b = np.arange(len(counts))
        bars = ax2.barh(y_b, counts.values, color=col_b,
                        edgecolor='white', linewidth=0.5)
        ax2.set_yticks(y_b)
        ax2.set_yticklabels(counts.index, fontsize=7.5)
        ax2.set_xlabel('Number of patients')
        xmax_b = float(counts.max()) * 1.18
        ax2.set_xlim(0, max(xmax_b, 5))
        for i, v in enumerate(counts.values):
            ax2.text(v + counts.max() * 0.015, i, f'{int(v)}',
                     va='center', fontsize=7.5, color=GRAY_DARK)
    else:
        ax2.text(0.5, 0.5, 'No trigger data',
                 ha='center', va='center', transform=ax2.transAxes,
                 color=GRAY_MED)
        ax2.axis('off')
    ax2.set_title('Trigger stage breakdown', fontsize=9.5, pad=6)

    # ── C: Trigger-to-immune delay ──
    ax3 = fig.add_subplot(gs[1, 0])
    panel_label(ax3, 'C')
    delay = pw.loc[(pw['arm_allegiance'] == 'Adaptive On Demand') &
                   (pw['trigger_day'] < 9999) &
                   (pw['actual_day'] < 9999),
                   'trigger_to_actual_days'].dropna().values
    if len(delay):
        ax3.hist(delay, bins=20, color=COLOR_DYN, alpha=0.7,
                 edgecolor='white', linewidth=0.4)
        ax3.axvline(0, color=GRAY_MED, ls='--', lw=0.8)
        ax3.axvline(90, color='#C0392B', ls='--', lw=0.9)
        # Extend xlim past 90 so the grace-cap label can sit OUTSIDE the data
        # area (otherwise the rotated text overlapped histogram bars near x=90).
        x_lo, x_hi = ax3.get_xlim()
        ax3.set_xlim(x_lo, max(x_hi, 105))
        ymax_c = ax3.get_ylim()[1]
        ax3.text(91, ymax_c * 0.97, '90-d grace cap',
                 fontsize=7.0, color='#C0392B', va='top', ha='left')
        ax3.set_xlabel('Days from trigger to first ' + d.early_rx)
        ax3.set_ylabel('Number of patients')
        ax3.text(0.03, 0.97,
                 f'median = {np.median(delay):.0f} d\n'
                 f'IQR = {np.percentile(delay,25):.0f}\u2013'
                 f'{np.percentile(delay,75):.0f} d',
                 transform=ax3.transAxes, fontsize=7.5,
                 ha='left', va='top', bbox=STATS_BOX)
    else:
        ax3.text(0.5, 0.5,
                 'No delay data\n(no compliant triggered patients)',
                 ha='center', va='center',
                 transform=ax3.transAxes, color=GRAY_MED)
    ax3.set_title('Trigger \u2192 immune delay (compliant)',
                  fontsize=9.5, pad=6)

    # ── D: Allegiance breakdown by clinical-timing category ──
    ax4 = fig.add_subplot(gs[1, 1])
    panel_label(ax4, 'D')
    # Build cross-tab: rows = allegiance, cols = timing buckets
    timing_buckets = ['Early concurrent (<=42d)',
                      'During-HAIC (>42d, <= last HAIC)',
                      'Maintenance (> last HAIC)',
                      'Never']
    allegiance_order = ['Early Combination',
                        'Adaptive On Demand',
                        'Non-adherent']
    # Restrict to those with allegiance recorded
    sub = pw[pw['arm_allegiance'].isin(allegiance_order)].copy()
    color_map = {
        'Early concurrent (<=42d)':         COLOR_EARLY,
        'During-HAIC (>42d, <= last HAIC)': COLOR_DYN,
        'Maintenance (> last HAIC)':        COLOR_GREEN,
        'Never':                            GRAY_LIGHT,
    }
    counts = (sub.groupby(['arm_allegiance', 'timing'])
                 .size().unstack(fill_value=0)
                 .reindex(index=allegiance_order, fill_value=0)
                 .reindex(columns=timing_buckets, fill_value=0))
    # Stacked horizontal bars
    y_pos = np.arange(len(allegiance_order))
    cumsum = np.zeros(len(allegiance_order))
    # Per-row totals (used to set a proportional label threshold)
    row_totals = counts.sum(axis=1).values.astype(float)
    # Track label positions so adjacent in-bar labels can't collide.
    # Each entry: (x_center, y_row) of an already-placed label.
    placed_labels: list[tuple[float, int]] = []
    # Minimum horizontal gap (in data units) between two label centers in the
    # same row. Set per-row from the row total so wide bars get tight labels
    # and narrow bars get more breathing room.
    x_total = float(counts.values.sum()) if counts.size else 1.0
    for tcol in timing_buckets:
        vals = counts[tcol].values
        if vals.sum() == 0:
            continue
        ax4.barh(y_pos, vals, left=cumsum,
                 color=color_map[tcol], edgecolor='white', linewidth=0.5,
                 label=tcol)
        # Label segments that are LARGE enough to host an in-bar number and
        # at least MIN_GAP from any previously placed label in the same row.
        # Stricter than before (was 12% / 8 patients) to avoid the "0741"
        # collision seen previously when 3+ small adjacent segments overlapped.
        for i, v in enumerate(vals):
            if row_totals[i] <= 0:
                continue
            x_center = cumsum[i] + v / 2
            seg_frac = v / row_totals[i]
            min_gap = max(row_totals[i] * 0.07, x_total * 0.025)
            too_close = any(j == i and abs(x_center - xc) < min_gap
                            for xc, j in placed_labels)
            if seg_frac >= 0.18 and v >= 30 and not too_close:
                ax4.text(x_center, y_pos[i], f'{int(v)}',
                         ha='center', va='center', fontsize=7.2,
                         color='white', fontweight='bold',
                         path_effects=[
                             pe.Stroke(linewidth=1.2, foreground='black',
                                       alpha=0.55),
                             pe.Normal(),
                         ])
                placed_labels.append((x_center, i))
        cumsum += vals
    ax4.set_yticks(y_pos)
    _alg_display = {'Adaptive On Demand': 'Biomarker-guided'}
    ax4.set_yticklabels([_alg_display.get(a, a) for a in allegiance_order],
                        fontsize=7.5)
    ax4.set_xlabel(f'Number of patients receiving {d.early_rx}')
    # Move legend BELOW the panel to avoid colliding with the title.
    ax4.legend(fontsize=6.5, loc='upper center', frameon=False,
               bbox_to_anchor=(0.5, -0.20), ncol=2,
               handletextpad=0.4, columnspacing=0.9)
    ax4.set_title('Allegiance \u00d7 timing of immune therapy',
                  fontsize=9.5, pad=8)
    # Total annotation per row
    for i, total in enumerate(cumsum):
        ax4.text(total + cumsum.max() * 0.015, y_pos[i],
                 f'  n={int(total)}', va='center', fontsize=7.0,
                 color=GRAY_DARK)

    fig.suptitle(f'Trigger Mechanics & Adherence \u2014 {d.label}',
                 fontsize=11.5, fontweight='bold', y=1.00)
    save_fig(fig, d.out_dir, 'eFig_Quality_07_Trigger_Adherence')
# =============================================================================
# eFig_Quality_07, Cohort-D variant
# =============================================================================
ADHERENCE_ORDER = [
    'Adherent: add-on as triggered',
    'Adherent: no trigger, no add-on',
    'Non-adherent: added before trigger',
    'Non-adherent: added without trigger',
    'Non-adherent: not added within grace',
    'Non-adherent: wrong add-on type',
]
ADHERENCE_COLOR = {
    'Adherent: add-on as triggered':        COLOR_GREEN,
    'Adherent: no trigger, no add-on':      '#7FD4C1',
    'Non-adherent: added before trigger':   '#F0B27A',
    'Non-adherent: added without trigger':  '#D98880',
    'Non-adherent: not added within grace': COLOR_GRAY,
    # The deviation that only exists in this design gets its own colour so the
    # reader can see at a glance how much of the censoring it accounts for.
    'Non-adherent: wrong add-on type':      COLOR_PURP,
    'Adherent: add-on as required':         COLOR_GREEN,
    'Adherent: no add-on':                  '#7FD4C1',
    'Non-adherent: not started by day 14':  '#5D6D7E',
    'Died before the deviation date':       '#BDBDBD',
}
TIMING_ORDER = ['Adherent: add-on as required', 'Adherent: no add-on', 'Died before the deviation date',
                'Non-adherent: added before trigger', 'Non-adherent: added without trigger',
                'Non-adherent: not added within grace', 'Non-adherent: not started by day 14',
                'Non-adherent: wrong add-on type']


def plot_fig07_engine_timing(d: CohortData):
    """Trigger mechanics and adherence for the timing cohorts, from the engine's per-clone verdict.

    Panels A-C describe the biomarker-guided arm (trigger day, rule that fired, trigger-to-add-on interval);
    panel D gives every clone's adherence category in both arms. A clone whose deviation date fell after its
    death was never artificially censored; it is shown as 'Died before the deviation date'.
    """
    a = d.adher.copy()
    for c in ('arm_trigger_day', 'addon_day'):
        a[c] = pd.to_numeric(a[c], errors='coerce')
    a.loc[a.adherence.str.startswith('Non') & (a.censored == 0), 'adherence'] = 'Died before the deviation date'
    g = a[a.arm == 'dynamic'].copy()
    rx_dyn = RX_TEXT.get(d.cohort, ('add-on', 'add-on'))[1]

    fig = plt.figure(figsize=(8.6, 7.0))
    gs = fig.add_gridspec(2, 2, hspace=0.72, wspace=0.34)

    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, 'A')
    A_CAP = 730
    v = g.loc[g.arm_triggered == 1, 'arm_trigger_day'].dropna().values
    ax.hist(v[v <= A_CAP], bins=np.linspace(0, A_CAP, 25), color=COLOR_DYN, alpha=0.8,
            edgecolor='white', linewidth=0.4)
    ax.axvline(np.median(v), color=GRAY_DARK, ls='--', lw=0.8)
    ax.text(0.97, 0.95, f'triggered n = {len(v):,} of {len(g):,}\nmedian {np.median(v):.0f} d '
            f'(IQR {np.percentile(v, 25):.0f}\u2013{np.percentile(v, 75):.0f})',
            transform=ax.transAxes, ha='right', va='top', fontsize=6.6, bbox=STATS_BOX)
    if (v > A_CAP).any():
        ax.text(0.97, 0.55, f'{int((v > A_CAP).sum())} triggers beyond {A_CAP} d not shown',
                transform=ax.transAxes, fontsize=6.2, ha='right', color=GRAY_MED, style='italic')
    ax.set_xlim(0, A_CAP)
    ax.set_xlabel('Trigger day (days from T0)')
    ax.set_ylabel('Number of patients')
    ax.set_title(f'Trigger-day distribution ({d.dyn_label} arm)', fontsize=9.5, pad=6)

    ax2 = fig.add_subplot(gs[0, 1])
    panel_label(ax2, 'B')
    g['bucket'] = g['trigger_stage'].map(_stage_bucket)
    order = ['Never triggered', 'Layer 1 (cycle \u2264 3)', 'Layer 1 (cycle 4\u20135)',
             'Layer 1 (cycle \u2265 6)', 'Layer 1 (other)', 'Layer 2 (post-HAIC AFP/PIVKA)']
    order = [o for o in order if (g['bucket'] == o).any()]
    cnt = g['bucket'].value_counts()
    y = np.arange(len(order))
    ax2.barh(y, [cnt.get(o, 0) for o in order], color=COLOR_DYN, alpha=0.85, height=0.6)
    for yi, o in zip(y, order):
        ax2.text(cnt.get(o, 0), yi, f' {cnt.get(o, 0):,}', va='center', fontsize=6.8, color=GRAY_DARK)
    ax2.set_yticks(y)
    ax2.set_yticklabels(order, fontsize=7)
    ax2.invert_yaxis()
    ax2.set_xlim(0, max(cnt.max() * 1.18, 1))
    ax2.set_xlabel('Number of patients')
    ax2.set_title('Which rule fired', fontsize=9.5, pad=6)

    ax3 = fig.add_subplot(gs[1, 0])
    panel_label(ax3, 'C')
    sub = g[(g.arm_triggered == 1) & (g.addon_day < 9999)].copy()
    dl = (sub.addon_day - sub.arm_trigger_day).values
    C_LO, C_HI = -200, 400
    ax3.hist(dl[(dl >= C_LO) & (dl <= C_HI)], bins=np.linspace(C_LO, C_HI, 25), color=COLOR_DYN,
             alpha=0.8, edgecolor='white', linewidth=0.4)
    ax3.set_xlim(C_LO, C_HI)
    ax3.axvline(0, color=GRAY_MED, ls='--', lw=0.8)
    ax3.axvline(90, color='#C0392B', ls='--', lw=0.9)
    ax3.set_xlabel('Days from trigger to first ICI dose' if rx_dyn == 'ICI alone' else
                   'Days from trigger to ICI + antiangiogenic (later start)')
    ax3.set_ylabel('Number of patients')
    ax3.set_title('Trigger-to-add-on interval', fontsize=9.5, pad=6)
    note = (f'Triggered patients given the add-on (n = {len(dl):,}).\n'
            'Dashed red = 90-d grace cap; < 0 = given before the trigger.')
    out = int(((dl < C_LO) | (dl > C_HI)).sum())
    if out:
        note += f'\n{out} values outside {C_LO} to {C_HI} d not shown'
    ax3.text(0.0, -0.30, note, transform=ax3.transAxes, fontsize=6.2, va='top', ha='left',
             color=GRAY_MED, style='italic')

    ax4 = fig.add_subplot(gs[1, 1])
    panel_label(ax4, 'D')
    arms = [('dynamic', d.dyn_label), ('early_combo', d.early_label)]
    cats = [c for c in TIMING_ORDER if (a['adherence'] == c).any()]
    ypos = np.arange(len(arms))[::-1]
    seen = set()
    for i, (key, lbl) in enumerate(arms):
        cn = a[a.arm == key]['adherence'].value_counts()
        n_tot = int(cn.sum()); left = 0.0
        for cat in cats:
            v_ = int(cn.get(cat, 0))
            if not v_:
                continue
            ax4.barh(ypos[i], v_, left=left, height=0.5, color=ADHERENCE_COLOR[cat], edgecolor='white',
                     linewidth=0.6, label=None if cat in seen else cat)
            seen.add(cat)
            if v_ / n_tot >= 0.07:
                ax4.text(left + v_ / 2, ypos[i], f'{v_:,}', ha='center', va='center', fontsize=6.6,
                         color='white', fontweight='bold')
            left += v_
    ax4.set_yticks(ypos)
    ax4.set_yticklabels([lbl for _k, lbl in arms], fontsize=7.5)
    ax4.set_xlabel('Number of clones (of %s cloned into each arm)' % f'{len(g):,}')
    ax4.legend(fontsize=5.8, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.30), ncol=2)
    ax4.set_title('Strategy adherence and reason for artificial censoring', fontsize=9.5, pad=6)

    fig.suptitle(f'Trigger Mechanics and Adherence \u2014 {d.label}', fontsize=11.5, fontweight='bold', y=1.00)
    save_fig(fig, d.out_dir, 'eFig_Quality_07_Trigger_Adherence')


def _stage_bucket(stage) -> str:
    """Same bucketing as Panel B of the standard figure."""
    s = str(stage).lower()
    if s in ('never', '', 'nan'):
        return 'Never triggered'
    if 'layer2_post_haic' in s:
        return 'Layer 2 (post-HAIC AFP/PIVKA)'
    m = pd.Series([s]).str.extract(r'cycle(\d+)')[0].iloc[0]
    if pd.isna(m):
        return 'Layer 1 (other)'
    c = int(m)
    if c <= 3:
        return 'Layer 1 (cycle \u2264 3)'
    if c <= 5:
        return 'Layer 1 (cycle 4\u20135)'
    return 'Layer 1 (cycle \u2265 6)'


def plot_fig07_dual_dynamic(d: CohortData):
    """Trigger mechanics and adherence when BOTH arms are biomarker-guided.

    The standard figure reads pathway_classification_table.csv, whose allegiance
    taxonomy (early-combination / on-demand / non-adherent) presumes a timing
    contrast. Here each arm has its own cutpoints and there is a fourth deviation
    -- an add-on of the wrong type -- so this variant reads the engine's own
    per-arm verdict from R_adherence_table.csv instead.
    """
    if d.adher.empty:
        print('  [SKIP] eFig_Quality_07 \u2014 R_adherence_table.csv missing')
        return
    a = d.adher.copy()
    for c in ('arm_trigger_day', 'actual_immune_day', 'target_day'):
        a[c] = pd.to_numeric(a[c], errors='coerce')
    arms = [('dynamic', d.dyn_label, COLOR_DYN),
            ('early_combo', d.early_label, COLOR_EARLY)]

    fig = plt.figure(figsize=(8.6, 7.0))
    gs = fig.add_gridspec(2, 2, hspace=0.72, wspace=0.34)

    # -- A: trigger-day distribution, one curve per arm ---------------------
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, 'A')
    # Layer-2 monitoring can fire years out in long survivors (max 7,305 d), which
    # would flatten the clinically relevant range; clip the axis and report the tail.
    A_CAP = 730
    bins = np.linspace(0, A_CAP, 25)
    beyond = 0
    for key, lbl, col in arms:
        v = a.loc[(a.arm == key) & (a.arm_triggered == 1), 'arm_trigger_day'].dropna().values
        if not len(v):
            continue
        beyond += int((v > A_CAP).sum())
        ax.hist(v[v <= A_CAP], bins=bins, histtype='step', lw=1.5, color=col,
                label=f'{lbl}\nn = {len(v)}, median {np.median(v):.0f} d')
    ax.set_xlim(0, A_CAP)
    ax.set_xlabel('Trigger day (days from T0)')
    ax.set_ylabel('Number of patients')
    ax.legend(fontsize=6.2, frameon=False, loc='upper right', labelspacing=0.8)
    ax.set_ylim(top=ax.get_ylim()[1] * 1.28)   # headroom so the legend clears the peak
    if beyond:
        ax.text(0.97, 0.34, f'{beyond} triggers beyond {A_CAP} d not shown',
                transform=ax.transAxes, fontsize=6.2, ha='right', va='bottom',
                color=GRAY_MED, style='italic')
    ax.set_title('Trigger-day distribution, by strategy', fontsize=9.5, pad=6)

    # -- B: trigger-stage breakdown, grouped by arm -------------------------
    ax2 = fig.add_subplot(gs[0, 1])
    panel_label(ax2, 'B')
    a['bucket'] = a['trigger_stage'].map(_stage_bucket)
    order = ['Never triggered', 'Layer 1 (cycle \u2264 3)', 'Layer 1 (cycle 4\u20135)',
             'Layer 1 (cycle \u2265 6)', 'Layer 1 (other)', 'Layer 2 (post-HAIC AFP/PIVKA)']
    order = [o for o in order if (a['bucket'] == o).any()]
    y = np.arange(len(order))
    h = 0.38
    for i, (key, lbl, col) in enumerate(arms):
        cnt = a[a.arm == key]['bucket'].value_counts()
        ax2.barh(y + (h / 2 if i == 0 else -h / 2), [cnt.get(o, 0) for o in order],
                 height=h, color=col, alpha=0.85, label=lbl)
    ax2.set_yticks(y)
    ax2.set_yticklabels(order, fontsize=7)
    ax2.invert_yaxis()
    ax2.set_xlabel('Number of patients')
    ax2.legend(fontsize=6.6, frameon=False, loc='lower right')
    ax2.set_title('Which rule fired', fontsize=9.5, pad=6)

    # -- C: trigger-to-ICI delay --------------------------------------------
    ax3 = fig.add_subplot(gs[1, 0])
    panel_label(ax3, 'C')
    sub = a[(a.arm_triggered == 1) & a.actual_immune_day.notna()].copy()
    sub['delay'] = sub.actual_immune_day - sub.arm_trigger_day
    C_LO, C_HI = -200, 400
    dbins = np.linspace(C_LO, C_HI, 25)
    outside = 0
    for key, lbl, col in arms:
        v = sub.loc[sub.arm == key, 'delay'].dropna().values
        if not len(v):
            continue
        outside += int(((v < C_LO) | (v > C_HI)).sum())
        ax3.hist(v[(v >= C_LO) & (v <= C_HI)], bins=dbins, histtype='step',
                 lw=1.5, color=col, label=lbl)
    ax3.set_xlim(C_LO, C_HI)
    ax3.axvline(0, color=GRAY_MED, ls='--', lw=0.8)
    ax3.axvline(90, color='#C0392B', ls='--', lw=0.9)
    ax3.set_xlabel('Days from trigger to first immunotherapy')
    ax3.set_ylabel('Number of patients')
    ax3.set_ylim(top=ax3.get_ylim()[1] * 1.28)  # headroom so the legend clears the peak
    ax3.legend(fontsize=6.2, frameon=False, loc='upper right')
    ax3.set_title('Trigger-to-immunotherapy delay', fontsize=9.5, pad=6)
    note = ('dashed red = 90-d grace cap; < 0 = given before the trigger')
    if outside:
        note += f'\n{outside} values outside {C_LO} to {C_HI} d not shown'
    ax3.text(0.0, -0.34, note, transform=ax3.transAxes, fontsize=6.2,
             va='top', ha='left', color=GRAY_MED, style='italic')

    # -- D: adherence breakdown ---------------------------------------------
    ax4 = fig.add_subplot(gs[1, 1])
    panel_label(ax4, 'D')
    cats = [c for c in ADHERENCE_ORDER if (a['adherence'] == c).any()]
    ypos = np.arange(len(arms))[::-1]
    for i, (key, lbl, _c) in enumerate(arms):
        cnt = a[a.arm == key]['adherence'].value_counts()
        n_tot = int(cnt.sum())
        left = 0.0
        for cat in cats:
            v = int(cnt.get(cat, 0))
            if not v:
                continue
            ax4.barh(ypos[i], v, left=left, height=0.5,
                     color=ADHERENCE_COLOR[cat], edgecolor='white', linewidth=0.6,
                     label=cat if i == 0 else None)
            if v / n_tot >= 0.07:
                ax4.text(left + v / 2, ypos[i], f'{v}', ha='center', va='center',
                         fontsize=6.8, color='white', fontweight='bold')
            left += v
    ax4.set_yticks(ypos)
    ax4.set_yticklabels([lbl for _k, lbl, _c in arms], fontsize=7.5)
    ax4.set_xlabel('Number of patients (of %d cloned into each arm)' % len(a[a.arm == 'dynamic']))
    ax4.legend(fontsize=6.0, frameon=False, loc='upper center',
               bbox_to_anchor=(0.5, -0.30), ncol=2)
    ax4.set_title('Strategy adherence and reason for artificial censoring',
                  fontsize=9.5, pad=6)

    fig.suptitle(f'Trigger Mechanics and Adherence \u2014 {d.label}',
                 fontsize=11.5, fontweight='bold', y=1.00)
    save_fig(fig, d.out_dir, 'eFig_Quality_07_Trigger_Adherence')


def plot_fig08_sensitivity_landscape(d: CohortData):
    """Sensitivity forest + E-value tipping curve + bootstrap HR violin."""
    sens = d.sens.copy()
    for c in ('HR', 'CI_lo', 'CI_hi', 'P', 'E_value'):
        if c in sens.columns:
            sens[c] = pd.to_numeric(sens[c], errors='coerce')

    # Reorder analyses for narrative flow
    order_pref = [
        'main_weighted_cox',
        'iptw_only',
        'ipcw_only',
        'unweighted_intent_to_treat',
        'cox_per_protocol',
        'rmst_24mo',
        'truncate_w99',
        'truncate_w95',
        'sw_clip_5_95',
        'no_grace_period',
        'grace_28d',
    ]
    sens['order'] = sens['analysis'].apply(
        lambda x: order_pref.index(x) if x in order_pref else 99)
    sens = sens.sort_values('order').reset_index(drop=True)

    fig = plt.figure(figsize=(7.6, 5.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 1.0], wspace=0.40)

    # ── A: Sensitivity forest ──
    ax = fig.add_subplot(gs[0])
    panel_label(ax, 'A')
    n = len(sens)
    y = np.arange(n)[::-1]
    label_map = {
        'main_weighted_cox':           'Main (IPTW + IPCW Cox, robust SE)',
        'iptw_only':                   'IPTW only (no IPCW)',
        'ipcw_only':                   'IPCW only (no IPTW)',
        'unweighted_intent_to_treat':  'Unweighted ITT-style Cox',
        'cox_per_protocol':            'Per-protocol Cox',
        'rmst_24mo':                   'RMST 24 mo (HR-equivalent)',
        'truncate_w99':                'IPCW truncated at 99th %ile',
        'truncate_w95':                'IPCW truncated at 95th %ile',
        'sw_clip_5_95':                'PS clipped at 5\u201395%',
        'no_grace_period':             'No grace period',
        'grace_28d':                   '28-d grace (Strategy A)',
    }
    for i, row in sens.iterrows():
        yi = y[i]
        if pd.isna(row['HR']):
            ax.text(0.95, yi, 'NA', va='center', ha='right',
                    fontsize=7.5, color=GRAY_MED)
            continue
        col = COLOR_DYN if row['HR'] < 1 else COLOR_EARLY
        is_main = row['analysis'] == 'main_weighted_cox'
        marker = 'D' if is_main else 'o'
        ms = 70 if is_main else 38
        ax.plot([row['CI_lo'], row['CI_hi']], [yi, yi],
                color=col, lw=1.7 if is_main else 1.3,
                solid_capstyle='round', zorder=3)
        ax.scatter([row['HR']], [yi], marker=marker, s=ms, color=col,
                   edgecolors='white', linewidths=0.6, zorder=4)
    ax.axvline(1.0, color=GRAY_MED, ls='--', lw=0.7)
    ax.set_yticks(y)
    ax.set_yticklabels([label_map.get(a, a) for a in sens['analysis']],
                       fontsize=7.8)
    # Right-side numeric column
    xlim_hi = max(sens['CI_hi'].max() * 1.05, 2.0)
    xlim_lo = min(sens['CI_lo'].min() * 0.95, 0.20)
    ax.set_xlim(xlim_lo, xlim_hi * 1.55)
    for i, row in sens.iterrows():
        if pd.isna(row['HR']): continue
        ax.text(xlim_hi * 1.02, y[i],
                f'{row["HR"]:.2f} ({row["CI_lo"]:.2f}\u2013{row["CI_hi"]:.2f})  '
                f'P={fmt_p_short(row["P"])}',
                fontsize=7.2, va='center', color=GRAY_DARK)
    ax.set_xlabel(f'Hazard ratio ({d.dyn_label} vs {d.early_label})')
    ax.set_xscale('log')
    ax.set_xticks([0.3, 0.5, 0.75, 1.0, 1.5, 2.0])
    ax.get_xaxis().set_major_formatter(mticker.FuncFormatter(
        lambda x, _: f'{x:g}'))
    ax.set_title('Sensitivity analyses', fontsize=10, pad=6)

    # ── B: E-value tipping ──
    ax2 = fig.add_subplot(gs[1])
    panel_label(ax2, 'B')
    rr = max(d.hr, 1 / d.hr)  # observed RR (same direction as HR for rare event)
    rr_lo = max(d.hr_hi, d.hr_lo)
    e_obs = d.evalue
    e_obs_ci = (rr_lo + np.sqrt(rr_lo * (rr_lo - 1)))  # Approx for CI bound
    # Curve of E-values for hypothetical "true" RR values that would explain away
    rr_grid = np.linspace(1.0, max(rr * 1.3, 2.5), 200)
    e_grid  = rr_grid + np.sqrt(rr_grid * (rr_grid - 1))
    ax2.plot(rr_grid, e_grid, color=GRAY_DARK, lw=1.5)
    # Mark the observed E-value
    ax2.scatter([rr], [e_obs], s=70, color=COLOR_DYN, marker='D', zorder=5,
                edgecolors='white', linewidths=0.6,
                label=f'Observed (RR={rr:.2f}, E={e_obs:.2f})')
    ax2.plot([rr, rr], [0, e_obs], color=COLOR_DYN, ls=':', lw=0.8)
    ax2.plot([1, rr], [e_obs, e_obs], color=COLOR_DYN, ls=':', lw=0.8)
    ax2.set_xlabel('Effect size (RR)')
    ax2.set_ylabel('E-value')
    ax2.set_xlim(1.0, rr_grid.max())
    ax2.set_ylim(0, e_grid.max() * 1.05)
    ax2.legend(fontsize=7.5, loc='upper left', frameon=False)
    ax2.text(0.97, 0.05,
             f'Unmeasured confounder must associate with both\n'
             f'treatment & outcome on RR scale \u2265 {e_obs:.2f}\n'
             f'to fully explain away the observed effect.',
             transform=ax2.transAxes, fontsize=7.0, ha='right', va='bottom',
             color=GRAY_MED, style='italic')
    ax2.set_title('E-value tipping point', fontsize=10, pad=6)

    fig.suptitle(f'Sensitivity Landscape \u2014 {d.label}',
                 fontsize=11.5, fontweight='bold', y=1.02)
    save_fig(fig, d.out_dir, 'eFig_Quality_08_Sensitivity')


# =============================================================================
# Fig 09: Follow-up summary (TARGET item 10)
# =============================================================================
def plot_fig09_followup(d: CohortData):
    """Follow-up summary: reverse-Kaplan-Meier (potential FU completeness),
    median FU + IQR, end-of-FU reasons, person-time."""
    if d.fu_summary.empty:
        print('  fig09: R_followup_summary.csv missing — skipping')
        return

    fig = plt.figure(figsize=(7.6, 6.2))
    gs = fig.add_gridspec(2, 2, hspace=0.50, wspace=0.32)

    # ── A: Reverse Kaplan-Meier (Schemper-Smith style) ──
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, 'A')
    if not d.fu_revkm.empty:
        for arm_name, color, label in [
            ('dynamic',     COLOR_DYN,   d.dyn_label),
            ('early_combo', COLOR_EARLY, d.early_label),
        ]:
            sub = d.fu_revkm[d.fu_revkm['arm'] == arm_name].sort_values('time')
            if sub.empty: continue
            ax.plot(sub['time'], sub['surv'],
                    drawstyle='steps-post', color=color, lw=1.8, label=label)
        ax.set_xlim(0, 36)
        ax.set_ylim(0, 1.02)
        ax.set_xlabel('Time (months)')
        ax.set_ylabel('Probability of remaining\nuncensored (reverse KM)')
        ax.legend(fontsize=7.5, loc='lower left', frameon=False)
    else:
        ax.text(0.5, 0.5, 'reverse-KM data unavailable',
                ha='center', va='center', transform=ax.transAxes, color=GRAY_MED)
    ax.set_title('Potential follow-up (reverse KM)', fontsize=9.5, pad=6)

    # ── B: Median follow-up + IQR ──
    ax2 = fig.add_subplot(gs[0, 1])
    panel_label(ax2, 'B')
    fu = d.fu_summary.copy()
    fu_order = ['dynamic', 'early_combo']
    fu = fu.set_index('arm').reindex(fu_order)
    y_pos = np.arange(len(fu))[::-1]
    colors = [COLOR_DYN if a == 'dynamic' else COLOR_EARLY for a in fu.index]
    for i, (arm, row) in enumerate(fu.iterrows()):
        yi = y_pos[i]
        col = colors[i]
        ax2.plot([row['iqr_lo_months'], row['iqr_hi_months']], [yi, yi],
                 color=col, lw=4.5, solid_capstyle='round', alpha=0.55, zorder=3)
        ax2.scatter([row['median_fu_months']], [yi], color=col, s=90,
                    marker='D', zorder=4, edgecolors='white', linewidths=0.7)
        ax2.text(row['iqr_hi_months'] + 0.5, yi,
                 f'  median {row["median_fu_months"]:.1f}m '
                 f'(IQR {row["iqr_lo_months"]:.1f}–{row["iqr_hi_months"]:.1f})',
                 va='center', fontsize=7.6, color=GRAY_DARK)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([d.dyn_label if a == 'dynamic' else d.early_label
                         for a in fu.index], fontsize=8)
    ax2.set_xlabel('Follow-up (months)')
    xmax_b = max(fu['iqr_hi_months'].max() * 1.95, 25)
    ax2.set_xlim(0, xmax_b)
    ax2.set_ylim(-0.5, len(fu) - 0.5)
    ax2.set_title('Median follow-up + IQR', fontsize=9.5, pad=6)

    # ── C: End-of-follow-up reasons (stacked) ──
    ax3 = fig.add_subplot(gs[1, 0])
    panel_label(ax3, 'C')
    bar_data = []
    for arm in fu_order:
        if arm not in fu.index: continue
        r = fu.loc[arm]
        bar_data.append((arm,
                         int(r['n_events']),
                         int(r['n_artificial_censor']),
                         int(r['n_admin_censor'])))
    if bar_data:
        y_pos = np.arange(len(bar_data))[::-1]
        events_v = np.array([x[1] for x in bar_data])
        art_v    = np.array([x[2] for x in bar_data])
        admin_v  = np.array([x[3] for x in bar_data])
        ax3.barh(y_pos, events_v, color='#922B21', edgecolor='white',
                 linewidth=0.6, label='Death (event)')
        ax3.barh(y_pos, art_v, left=events_v, color='#E67E22',
                 edgecolor='white', linewidth=0.6,
                 label='Artificial CCW censor')
        ax3.barh(y_pos, admin_v, left=events_v + art_v, color='#7F8C8D',
                 edgecolor='white', linewidth=0.6,
                 label='Administrative censor')
        # Annotate counts inside each segment
        totals = events_v + art_v + admin_v
        for i, (arm, ev, ar, ad) in enumerate(bar_data):
            yi = y_pos[i]
            for x_left, w, txt in [
                (0,            ev, str(ev)),
                (ev,           ar, str(ar)),
                (ev + ar,      ad, str(ad)),
            ]:
                if w > totals[i] * 0.04:
                    ax3.text(x_left + w / 2, yi, txt, ha='center', va='center',
                             fontsize=7.0, color='white', fontweight='bold')
        ax3.set_yticks(y_pos)
        ax3.set_yticklabels([d.dyn_label if x[0] == 'dynamic' else d.early_label
                             for x in bar_data], fontsize=8)
        ax3.set_xlabel('Number of clones')
        ax3.legend(fontsize=7.0, loc='upper center', frameon=False,
                   bbox_to_anchor=(0.5, 1.30), ncol=3,
                   handletextpad=0.4, columnspacing=0.8)
    ax3.set_title('End-of-follow-up reasons', fontsize=9.5, pad=20)

    # ── D: Person-time + summary text ──
    ax4 = fig.add_subplot(gs[1, 1])
    panel_label(ax4, 'D')
    ax4.axis('off')
    ax4.set_xlim(0, 10); ax4.set_ylim(0, 10)
    ax4.text(5, 9.5, 'Person-time and follow-up totals',
             ha='center', fontsize=9.5, fontweight='bold', color=GRAY_DARK)
    # Two-row stacked card per arm to avoid column collision with long arm labels
    ax4.plot([0.3, 9.7], [9.0, 9.0], color=GRAY_DARK, lw=0.8)
    for i, arm in enumerate(fu_order):
        if arm not in fu.index: continue
        r = fu.loc[arm]
        col = COLOR_DYN if arm == 'dynamic' else COLOR_EARLY
        lbl = d.dyn_label if arm == 'dynamic' else d.early_label
        y_top = 8.5 - i * 1.7
        ax4.text(0.4, y_top, lbl, fontsize=8.0, color=col, fontweight='bold')
        ax4.text(0.4, y_top - 0.7,
                 f"n (clones) = {int(r['n_total']):,}     "
                 f"Person-months = {r['person_months']:,.0f}",
                 fontsize=7.4, color=GRAY_DARK)
        ax4.text(0.4, y_top - 1.2,
                 f"Max FU = {r['max_fu_months']:.1f} mo     "
                 f"Events = {int(r['n_events']):,}",
                 fontsize=7.4, color=GRAY_DARK)

    # Methodological note
    ax4.text(0.4, 4.7,
             'Reverse Kaplan–Meier is computed by flipping event indicator\n'
             '(censor = 1, death = 0); the resulting "survival" curve estimates\n'
             'the probability of remaining uncensored over time, providing a\n'
             'fair view of follow-up completeness independent of mortality\n'
             '(Schemper & Smith 1996, Stat Med). Curves separate when one\n'
             'arm incurs more artificial censoring under CCW.',
             fontsize=7.0, color=GRAY_MED, style='italic',
             linespacing=1.5, va='top')

    fig.suptitle(f'Follow-up Completeness & Person-Time — {d.label}',
                 fontsize=11.0, fontweight='bold', y=1.00)
    save_fig(fig, d.out_dir, 'eFig_Quality_09_FollowUp')


# =============================================================================
# Fig 10: Pre-MICE missingness pattern (TARGET item 11)
# =============================================================================
def plot_fig10_missingness(d: CohortData):
    """Pre-imputation missingness by treatment received + MICE methodology box."""
    if d.miss.empty:
        print('  fig10: R_missingness.csv missing — skipping')
        return
    miss = d.miss.copy()
    miss['pct_missing'] = pd.to_numeric(miss['pct_missing'], errors='coerce')

    # Order variables by overall missingness (descending)
    order = (miss[miss['group'] == 'Overall']
             .sort_values('pct_missing', ascending=True)['variable'].tolist())
    label_map = {
        'age': 'Age', 'sex': 'Sex', 'alt': 'ALT', 'ast': 'AST',
        'tbil': 'Total bilirubin', 'alb': 'Albumin', 'inr': 'INR',
        'plt': 'Platelet', 'creatinine': 'Creatinine',
        'tumor_max_diameter_cm': 'Max tumour size',
        'pvtt_classification': 'PVTT classification',
        'distant_metastasis': 'Distant metastasis',
        'lymph_node_metastasis': 'Lymph-node metastasis',
        'ascites': 'Ascites', 'afp': 'AFP', 'pivka': 'PIVKA',
        'albi_score': 'ALBI score', 'neut': 'Neutrophil',
        'lymph': 'Lymphocyte', 'mono': 'Monocyte',
        'nlr': 'NLR', 'plr': 'PLR',
    }

    fig = plt.figure(figsize=(8.4, max(5.0, 0.22 * len(order) + 2.4)))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1.0], wspace=0.35)

    # ── A: dot-plot of % missing by group ──
    ax = fig.add_subplot(gs[0])
    panel_label(ax, 'A')
    n = len(order)
    y_pos = np.arange(n)
    groups = [
        ('Overall',                          GRAY_DARK,   'Overall'),
        ('Received early add-on (factual)',  COLOR_DYN,   'Received early add-on'),
        ('HAIC alone (factual)',             COLOR_EARLY, 'HAIC alone'),
    ]
    handles = []
    for grp_key, color, leg_label in groups:
        sub = miss[miss['group'] == grp_key].set_index('variable').reindex(order)
        marker = 'D' if grp_key == 'Overall' else 'o'
        size   = 36 if grp_key == 'Overall' else 28
        h = ax.scatter(sub['pct_missing'].values, y_pos,
                       marker=marker, s=size, color=color,
                       edgecolors='white', linewidths=0.4, zorder=4,
                       label=leg_label)
        handles.append(h)
        # Connecting line to 0 for the Overall marker
        if grp_key == 'Overall':
            for yi, v in zip(y_pos, sub['pct_missing'].values):
                if pd.notna(v):
                    ax.plot([0, v], [yi, yi], color=GRAY_VLIGHT, lw=0.6, zorder=2)
    # Threshold marks
    for thr, ls, txt in [(5, ':', '5%'), (15, '--', '15%')]:
        ax.axvline(thr, color=GRAY_MED, ls=ls, lw=0.7)
        ax.text(thr, n - 0.5, f' {txt}', fontsize=7.0, color=GRAY_MED, va='top')
    ax.set_yticks(y_pos)
    ax.set_yticklabels([label_map.get(v, v) for v in order], fontsize=7.5)
    ax.set_xlabel('% missing (pre-MICE)')
    xmax = max(miss['pct_missing'].max() * 1.10, 8)
    ax.set_xlim(0, xmax)
    ax.set_ylim(-0.7, n - 0.3)
    ax.legend(handles=handles, fontsize=7.5, loc='lower right', frameon=False)
    ax.set_title('Baseline missingness before imputation, by treatment received',
                 fontsize=9.5, pad=8)

    # ── B: MICE methodology summary ──
    ax2 = fig.add_subplot(gs[1])
    panel_label(ax2, 'B')
    ax2.axis('off')
    ax2.set_xlim(0, 10); ax2.set_ylim(0, 10)
    ax2.text(5, 9.7, 'Imputation methodology',
             ha='center', fontsize=10, fontweight='bold', color=GRAY_DARK)

    # Stats from the table
    overall = miss[miss['group'] == 'Overall']
    n_pat   = int(overall['n_total'].iloc[0]) if not overall.empty else 0
    worst   = overall.sort_values('pct_missing', ascending=False).head(3)
    n_any_miss = int((overall['pct_missing'] > 0).sum())

    body = (
        f'Cohort N (this analysis): {n_pat:,}\n'
        f'Variables with any missing: {n_any_miss}/{len(order)}\n\n'
        '── Method (multiple imputation) ──\n'
        'MICE via sklearn IterativeImputer\n'
        '  • base learner: Random Forest\n'
        '  • random_state = 42\n'
        '  • Step 1 — rule-based fill\n'
        '      hbsag (HBV→Positive), distant\n'
        '      and lymph-node mets (mode)\n'
        '  • Step 2 — MICE (missing < 15%)\n'
        '      LFTs, CBC, AFP, tumour size\n'
        '  • Step 3 — MICE (missing 15–21%)\n'
        '      coagulation panel, PIVKA\n'
        '  • Step 4 — recompute derived\n'
        '      ALBI, Child–Pugh, BCLC,\n'
        '      AFP/PIVKA categorical flags\n\n'
        '── Sensitivity ──\n'
        'TTE engine additionally applies a\n'
        'median backstop on PS covariates\n'
        '(no-op for already-imputed inputs).'
    )
    ax2.text(0.3, 9.0, body, fontsize=7.4, color=GRAY_DARK,
             va='top', linespacing=1.45)

    if len(worst) > 0:
        worst_lines = '; '.join(
            f'{label_map.get(v, v)} {p:.1f}%'
            for v, p in zip(worst['variable'], worst['pct_missing'])
        )
        ax2.text(0.3, 0.5,
                 f'Top-3 missing (overall):\n{worst_lines}',
                 fontsize=6.8, color=GRAY_MED, style='italic',
                 va='bottom', linespacing=1.4)

    fig.suptitle(f'Baseline Missingness & MICE Imputation — {d.label}',
                 fontsize=11, fontweight='bold', y=1.00)
    save_fig(fig, d.out_dir, 'eFig_Quality_10_Missingness')


if __name__ == '__main__':
    main(sys.argv)
