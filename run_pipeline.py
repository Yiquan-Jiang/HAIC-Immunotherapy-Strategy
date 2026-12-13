#!/usr/bin/env python3
"""
run_pipeline.py — run every analysis and figure of the manuscript in dependency order

## 为什么每一步都要产物校验

多个脚本在找不到输入时只打印 "SKIP: ... not found" 然后**正常退出（exit 0）**。
第一版运行器只看 returncode，于是 RCS 链整条跑空却报"成功"，Figure 6 全是 N/A。
所以每一步都声明 `expect`：一组「必须存在且非退化」的产物 glob。校验不过 = 失败。

用法：
    python3 run_pipeline.py            # 全跑
    python3 run_pipeline.py rcs tte    # 只跑某几组
    python3 run_pipeline.py --list
"""
import os
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO / "common"))
from paths import WORKSPACE  # noqa: E402
SB = Path(WORKSPACE)                      # all inputs / outputs live here
S1 = "01_survival_comparison"
S2 = "02_subgroup_analysis"
S3 = "03_treatment_timelines"
RCS = "04_rcs_interaction"
FOREST = "05_interaction_forest"
TTE = "06_target_trial_emulation"
EXT = "07_external_benchmark"
FIG = "08_figure_assembly"
QC = "09_quality_control"
S1R = "results"
S1F = "figures"
TTEO = "output"
TTE_DATA = "{SB}/data/tidy_data"
TTER = f"{TTEO}/step3_tte/IT_RULES_R_cohorts"
TTE_ABD = ["cohort_7group_psm02", "cohort_3matched", "cohort_adaptiveI_vs_triplet"]   # Cohorts A, B, D

E8 = {"EIGHT_GROUP": "1"}
MIN_PNG = 20_000          # 小于此体积的 PNG 视为画空了
COMPOSITES = ["THEN_IT", "THEN_I", "THEN_T", "T_CONC", "I_CONC", "IT_CONC"]

# (组, 名称, 解释器, 脚本, argv, env, expect)
#   expect: 相对沙盒根的 glob 列表；每条至少要命中一个非退化文件
STEPS = [
    # ── Stage-1 ─────────────────────────────────────────────────────────
    ("stage1", "step3_psm", "Rscript", f"{S1}/01_propensity_score_matching.R", [], E8,
     [f"{S1R}/psm_balance_tables_complete_8group/survival_analysis_final.csv",
      f"{S1R}/psm_balance_tables_complete_8group/matched_ids_28_*.csv"]),
    ("stage1", "step3b_iptw", "Rscript", f"{S1}/02_iptw_cbps_survival.R", [], E8,
     [f"{S1R}/psm_vs_template_8group/survival_gps_final.csv",
      f"{S1R}/psm_vs_template_8group/iptw_rmst_diff.csv"]),
    ("stage1", "rmst_bootstrap_ci", "Rscript", f"{S1}/15_rmst_bootstrap_ci.R", [], E8,
     [f"{S1R}/psm_vs_template_8group/iptw_rmst_bootstrap_reps.csv"]),
    ("stage1", "step4_km", "python3", f"{S1}/03_kaplan_meier_curves.py", [], E8,
     [f"{S1F}/km_8group/*.png"]),
    ("stage1", "step4b_km_template", "python3", f"{S1}/04_kaplan_meier_matched_pairs.py",
     [], E8, [f"{S1F}/km_8group/km_7groups_template_matched.png"]),
    ("stage1", "step4c_rmst", "python3", f"{S1}/05_rmst_and_landmark.py", [], E8,
     [f"{S1F}/km_8group/rmst_forest.png", f"{S1F}/km_8group/landmark_survival.png"]),
    ("stage1", "step5d_forest_sysit", "python3", f"{S1}/06_forest_vs_systemic_therapy.py",
     [], E8, [f"{S1F}/**/*forest*.png"]),
    ("stage1", "step5e_ow_vs_haic", "Rscript", f"{S1}/07_overlap_weighting_pairwise.R", [], {},
     [f"{S1R}/ow_vs_haic_alone_8group/ow_forest_data.csv"]),
    ("stage1", "step5e_ow_vs_sysit", "Rscript", f"{S1}/07_overlap_weighting_pairwise.R", [],
     {"OW_REF": "Systemic_I+T"},
     [f"{S1R}/ow_vs_systemic_it_8group/ow_forest_data.csv"]),
    ("stage1", "landmark_42_day", "Rscript", f"{S1}/16_landmark_42_day_sensitivity.R", [], {},
     [f"{S1R}/landmark42/ow_landmark42.csv", f"{S1R}/landmark42/psm_landmark42.csv"]),
    ("stage1", "step5f_forest_ow", "python3", f"{S1}/08_forest_overlap_weighting.py", [], E8,
     [f"{S1F}/ow_vs_haic_alone_8group/*.png"]),
    ("stage1", "step5g_km_ow", "python3", f"{S1}/10_kaplan_meier_overlap_weighting.py", [], E8,
     [f"{S1F}/**/*km*ow*.png"]),
    ("stage1", "step5h_baseline_ow", "Rscript", f"{S1}/11_baseline_tables_overlap_weighting.R", [], E8,
     [f"{S1R}/ow_vs_*_8group/tables/*"]),
    ("stage1", "step6_tables_love", "Rscript", f"{S1}/12_baseline_tables_and_love_plots.R", [], E8,
     [f"{S1R}/tables_8group/*.docx"]),
    ("stage1", "step6b_table1", "Rscript", f"{S1}/13_table1_overall.R", [], E8,
     ["tables/*"]),
    ("stage1", "psm_afp_pivka_dyn", "python3", f"{S1}/14_biomarker_trajectories_matched_pairs.py", [], E8,
     [f"{S1F}/psm_biomarker_dynamics/**/*.png"]),
    # ── 亚组 OW ──────────────────────────────────────────────────────────
    ("subgroup", "step7_subgroup_ow", "Rscript", f"{S2}/01_subgroup_overlap_weighting.R", [], E8,
     [f"{S1R}/subgroup_analysis/I/ow_subgroup_results_I.csv",
      f"{S1R}/subgroup_analysis/IT/ow_subgroup_results_IT.csv"]),
    ("subgroup", "step7_subgroup_plots", "python3", f"{S2}/02_subgroup_forest_plots.py", [], E8,
     [f"{S1F}/subgroup*/**/*.png"]),
    ("subgroup", "step7_ow_bal_table", "Rscript", f"{S2}/03_subgroup_balance_table.R", [], E8,
     [f"{S1R}/subgroup_analysis/*/ow_balance_table_full_*.csv"]),
    ("subgroup", "step7_ow_bal_figure", "python3", f"{S2}/04_subgroup_balance_figure.py", [], E8,
     [f"{S1F}/**/*balance*.png"]),
    ("subgroup", "step7_subgroup_psm", "python3", f"{S2}/05_subgroup_rmst_matched.py", [], E8,
     [f"{S1R}/subgroup_analysis/*/subgroup_survival_results_*.csv"]),
    # ── RCS × treatment 非线性交互 ───────────────────────────────────────
    #   顺序关键：00_build 生成 composite_*，00a 再就地追加 pre-IT 列。
    #   第一版把 00a 排在 00 前面，00a 全 SKIP(exit 0)、00 又重建为无 pre-IT 列，
    #   于是 Figure 6 六个面板全 N/A。
    ("rcs", "rcs_prepare_pairs", "python3", f"{RCS}/01_prepare_pairwise_datasets.py", [], {},
     ["rcs_cohorts/cohort_HAIC_alone_vs_HAIC_then_I.csv"]),
    ("rcs", "rcs_prepare_matched", "python3", f"{RCS}/02_prepare_matched_datasets.py", [], {},
     ["rcs_cohorts/cohort_0*.csv"]),
    ("rcs", "rcs_extract_preit", "python3", f"{RCS}/03_extract_pre_immunotherapy_labs_matched.py", [], {}, []),
    ("rcs", "rcs_prepare_composite", "python3", f"{RCS}/04_prepare_composite_datasets.py", [], {},
     ["rcs_cohorts/composite_THEN_I_cohort.csv"]),
    ("rcs", "rcs_composite_labs", "python3", f"{RCS}/05_extract_pre_immunotherapy_labs_composite.py", [], {},
     ["rcs_cohorts/composite_THEN_I_cohort.csv::afp_change_pre_it,pivka_change_pre_it,plr_pre_it"]),
    ("rcs", "rcs_preit_timing", "python3", f"{RCS}/06_plot_pre_immunotherapy_timing.py", [], {}, []),
    ("rcs", "rcs_dual_timescale", "Rscript", f"{RCS}/07_rcs_interaction_matched.R", [], {},
     [f"{TTEO}/step1_rcs_interaction/**/*.csv"]),
    ("rcs", "rcs_matrix_panel", "Rscript", f"{RCS}/08_rcs_matrix_panel_matched.R", [], {}, []),
    # 每个队列产出补充图 S2–S7 那批 all_*_combined_4col.png
    *[("rcs", f"rcs_composite_{k}", "Rscript", f"{RCS}/09_rcs_interaction_composite_iptw.R", [],
       {"AFP_PIVKA_COHORT": k},
       [f"{TTEO}/step1_rcs_interaction/afp_pivka_composite/{k}/total_os/*.png"])
      for k in COMPOSITES],
    *[("rcs", f"rcs_matrix_{k}", "Rscript", f"{RCS}/10_rcs_matrix_panel_composite_iptw.R", [],
       {"AFP_PIVKA_COHORT": k},
       [f"{TTEO}/step1_rcs_interaction/afp_pivka_composite/{k}/**/*.png"])
      for k in COMPOSITES],
    ("rcs", "rcs_nlr_plr_indep", "Rscript", f"{RCS}/11_nlr_plr_independence.R", [], {}, []),
    ("rcs", "rcs_pubfig_iptw", "Rscript",
     f"{RCS}/12_publication_panels_iptw.R", [], {},
     [f"{TTEO}/step1_rcs_interaction/**/total_os/Fig_Main_RCS_5indicators.png"]),
    ("rcs", "rcs_pubfig_psm", "Rscript",
     f"{RCS}/13_publication_panels_psm.R", [], {}, []),
    ("rcs", "decision_date_matching", "Rscript", f"{RCS}/14_decision_date_matching.R", [], {},
     [f"{TTEO}/step1_rcs_interaction/decision_date_matching/decision_date_results.csv"]),
    # ── TTE ─────────────────────────────────────────────────────────────
    ("tte", "tte_cohorts", "Rscript", f"{TTE}/01_tte_engine.R", [TTE_DATA], {},
     [f"{TTER}/{c}/{f}" for c in TTE_ABD for f in ("R_main_results.csv", "tv_pp_full.rds")]),
    # Cohort C 的时间零点是首剂 ICI，单独一个脚本
    ("tte", "tte_cohort_c", "Rscript", f"{TTE}/03_tte_cohort_c_first_ici.R", [], {},
     [f"{TTER}/cohort_C_ici_t0/R_main_results.csv", f"{TTEO}/step3_tte/cohortC_ici_t0/safety/E1_grade3_lab_cif.csv"]),
    # IPCW 精简变量集敏感性（A、B、D 各跑一遍）
    ("tte", "tte_sens_ipcwmin", "Rscript", f"{TTE}/01_tte_engine.R", [TTE_DATA],
     {"TTE_IPCW_MINIMAL": "1", "TTE_OUT_SUFFIX": "_ipcwmin"},
     [f"{TTER}/{c}_ipcwmin/R_main_results.csv" for c in TTE_ABD]),
    ("tte", "tte_figures", "python3", f"{TTE}/02_tte_figures.py", [], {},
     [f"{TTER}/{c}/R_Fig1_KM_full.png" for c in TTE_ABD + ["cohort_C_ici_t0"]]),
    # 质控图 06 读这里产出的 R_tv_ph_*.csv，必须排在 tte_quality 之前
    ("tte", "tte_ph_panels", "Rscript", f"{TTE}/08_tte_ph_panels.R", [], {},
     [f"{TTER}/{c}/R_tv_ph_dS.csv" for c in TTE_ABD + ["cohort_C_ici_t0"]]),
    ("tte", "tte_quality", "python3", f"{TTE}/04_tte_quality_figures.py", [], {},
     [f"{TTER}/cohort_3matched/eFig_Quality_04_PSOverlap.png",
      f"{TTER}/cohort_3matched/eFig_Quality_07_Trigger_Adherence.png"]),
    ("tte", "tte_quality_cohort_c", "python3", f"{TTE}/09_tte_quality_figures_cohort_c.py", [], {},
     [f"{TTER}/cohort_C_ici_t0/eFig_Quality_07_Trigger_Adherence.png"]),
    ("tte", "tte_safety", "Rscript", f"{TTE}/10_laboratory_safety.R", [], {},
     [f"{TTEO}/step3_tte/laboratory_safety/E1_grade3_lab_cif.csv"]),
    ("tte", "tte_safety_figures", "python3", f"{TTE}/11_safety_figures.py", [], {},
     [f"{TTEO}/step3_tte/laboratory_safety/eFig_safety_*.png"]),
    # ── TTE no-PSM 敏感性 ────────────────────────────────────────────────
    ("tte_nopsm", "nopsm_cohorts", "Rscript",
     f"{TTE}/sensitivity_no_psm/01_tte_engine_no_psm.R", [TTE_DATA], {},
     [f"{TTEO}/step3_tte/IT_RULES_R_cohorts_no_psm/*/R_main_results.csv"]),
    ("tte_nopsm", "nopsm_pathway", "Rscript",
     f"{TTE}/sensitivity_no_psm/03_tte_pathway_classification_no_psm.R",
     ["{SB}"], {}, []),
    ("tte_nopsm", "nopsm_figures", "python3",
     f"{TTE}/sensitivity_no_psm/02_tte_figures_no_psm.py", [], {}, []),
    ("tte_nopsm", "nopsm_quality", "python3",
     f"{TTE}/sensitivity_no_psm/04_tte_quality_figures_no_psm.py", [], {}, []),
    # ── 交互森林（step2_interaction_forest）────────────────────────────
    *[("forest", f"pubfig_{n.split('_')[0]}_{i}", "python3",
       f"{FOREST}/{n}", [], {},
       [f"{TTEO}/step2_interaction_forest/*/*.png"])
      for i, n in enumerate([
          "01_forest_deferred_ici_matched.py",
          "02_forest_deferred_ici_antiangiogenic_matched.py",
          "03_forest_concurrent_ici_antiangiogenic_matched.py",
          "04_forest_deferred_ici_iptw.py",
          "05_forest_deferred_ici_antiangiogenic_iptw.py",
          "06_forest_concurrent_ici_antiangiogenic_iptw.py"])],
    # ── 外部对照 ─────────────────────────────────────────────────────────
    ("ext", "ext_compare", "Rscript", f"{EXT}/01_compare_survival.R", [], {},
     ["external_benchmark/results/hr_summary.csv"]),
    ("ext", "ext_baseline_medians", "Rscript", f"{EXT}/02_baseline_medians.R", [], {},
     ["external_benchmark/results/tableS10_baseline_median_iqr.csv"]),
    ("ext", "ext_figure", "python3", f"{EXT}/03_benchmark_figure.py", [], {},
     ["external_benchmark/figures/benchmark_concurrent.png"]),
    # ── 杂图 ─────────────────────────────────────────────────────────────
    #   SWIM_NO_BOTTOM_LEGEND=1：四张面板不带底部图例条，底栏由
    #   swimmer_legend_bottom.png 单独提供、assemble_fig5 只贴一次。
    #   第一版漏了这个变量，导致 Figure 5 底部标签重复 5 次。
    ("misc", "swimmer", "Rscript", f"{S3}/01_swimmer_plots.R", [],
     {**E8, "SWIM_NO_BOTTOM_LEGEND": "1"},
     [f"{S1F}/swimmer_7groups/swimmer_HAIC_I_T_concurrent.png",
      f"{S1F}/swimmer_7groups/swimmer_legend_bottom.png"]),
    ("misc", "haic_to_target", "Rscript", f"{S3}/02_haic_to_antiangiogenic_interval.R",
     [], {}, []),
    # Supplementary Figs S22 / S23: treatment paths after HAIC alone.
    # 03_treatment_paths_after_haic_alone.py 先产出 out_treatment_paths/*.csv，再画 KM。
    ("misc", "treatment_paths", "python3",
     f"{S3}/03_treatment_paths_after_haic_alone.py", [], E8,
     [f"{S1R}/treatment_paths/haic_alone_treatment_paths_per_patient.csv"]),
    ("misc", "km_by_treatment_path", "python3",
     f"{S3}/04_kaplan_meier_by_treatment_path.py", [], E8,
     [f"{S1F}/km_haic_alone_paths/km_iptw_by_collapsed_path.png",
      f"{S1F}/km_haic_alone_paths/km_iptw_by_path_category.png"]),
    # ── 主图拼装 ─────────────────────────────────────────────────────────
    *[("figs", f"assemble_fig{i}", "python3", f"{FIG}/assemble_figure{i}.py", [], {},
       [f"figures_publication/Figure{i}.png"]) for i in range(2, 8)],
    ("figs", "build_figS1", "python3", f"{FIG}/build_figure_s1.py", [], {},
     ["figures_publication/FigureS1.png"]),
    # ── QC ───────────────────────────────────────────────────────────────
    ("qc", "check_qc", "python3", f"{QC}/balance_and_overlap_report.py", [], {}, []),
    ("qc", "derive_tte_cutpoints", "python3", f"{TTE}/06_derive_trigger_cutpoints.py", [], {}, []),
]


def check_expect(pattern: str) -> str | None:
    """返回 None 表示通过，否则返回失败原因。

    支持 `path::colA,colB` 语法：要求该 CSV 存在且这些列存在且有非空值。
    """
    if "::" in pattern:
        pat, cols = pattern.split("::", 1)
        hits = sorted(SB.glob(pat))
        if not hits:
            return f"无产物匹配 {pat}"
        import pandas as pd
        d = pd.read_csv(hits[0], low_memory=False)
        for c in cols.split(","):
            if c not in d.columns:
                return f"{hits[0].name} 缺列 {c}"
            if d[c].notna().sum() == 0:
                return f"{hits[0].name} 的 {c} 全为空"
        return None

    hits = [p for p in SB.glob(pattern) if p.is_file()]
    if not hits:
        return f"无产物匹配 {pattern}"
    if any(p.suffix == ".png" for p in hits):
        big = [p for p in hits if p.suffix == ".png" and p.stat().st_size >= MIN_PNG]
        if not big:
            return f"{pattern} 命中 {len(hits)} 个 PNG 但全部 <{MIN_PNG // 1024}KB（疑似画空）"
    return None


def run(step):
    grp, name, interp, rel, argv, env_extra, expect = step
    script = REPO / rel          # scripts live in the repository; SB is the workspace
    if not script.exists():
        return name, "MISSING", 0.0, f"脚本不存在: {rel}"
    log = SB / "logs" / f"{name}.log"
    env = {**os.environ, **env_extra}
    args = [a.replace("{SB}", str(SB)) for a in argv]
    t0 = time.time()
    # cwd=脚本目录 + 相对脚本名：R 的 commandArgs() 会把 --file= 里的空格换成 ~+~
    with log.open("w") as fh:
        p = subprocess.run([interp, script.name, *args], stdout=fh,
                           stderr=subprocess.STDOUT, env=env, cwd=str(script.parent))
    dt = time.time() - t0
    if p.returncode != 0:
        tail = log.read_text(errors="replace").strip().splitlines()[-3:]
        return name, "FAIL", dt, " | ".join(t.strip() for t in tail)
    problems = [m for m in (check_expect(e) for e in expect) if m]
    if problems:
        return name, "NO-OUTPUT", dt, "; ".join(problems)
    return name, "OK", dt, ""


def main():
    if "--list" in sys.argv:
        for g, n, *_ in STEPS:
            print(f"{g:10s} {n}")
        print(f"\n共 {len(STEPS)} 步")
        return
    only = [a for a in sys.argv[1:] if not a.startswith("-")]
    steps = [s for s in STEPS if not only or s[0] in only]
    (SB / "logs").mkdir(exist_ok=True)

    results = []
    for i, s in enumerate(steps, 1):
        print(f"[{i}/{len(steps)}] {s[0]}/{s[1]} …", flush=True)
        name, status, dt, msg = run(s)
        mark = {"OK": "    ok", "FAIL": "  FAIL",
                "NO-OUTPUT": "NO-OUT", "MISSING": "  MISS"}[status]
        print(f"        {mark}  {dt:6.1f}s  {msg[:160]}", flush=True)
        results.append((s[0], name, status, dt, msg))

    print("\n" + "=" * 78)
    bad = [r for r in results if r[2] != "OK"]
    print(f"完成 {len(results) - len(bad)}/{len(results)}   "
          f"总耗时 {sum(r[3] for r in results):.0f}s")
    if bad:
        print(f"\n未通过 {len(bad)} 步：")
        for g, n, st, dt, msg in bad:
            print(f"  [{st}] {g}/{n}\n        {msg[:300]}\n        日志: logs/{n}.log")
    print("=" * 78)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
