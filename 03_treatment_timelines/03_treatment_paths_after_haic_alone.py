#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
HAIC_alone（7 分组）患者 — 全程治疗路径统计
============================================
依据 `data/00_treatment_timeline.csv` 按时间排序的 episode，将 `surgery_type`
映射为简短英文 token（如 HAIC、RESECTION），拼接为路径字符串，例如：
  HAIC-HAIC-HAIC-RESECTION

患者集合：`data/analysis_ready.csv` 中 main_group == HAIC_alone（与主分析一致）。

输出：per-patient 明细 + 路径频数表（逐 episode / 合并连续相同类型 两种）。

用法:
  python3 03_treatment_paths_after_haic_alone.py
  python3 03_treatment_paths_after_haic_alone.py --top 80
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

# surgery_type -> 发表/英文友好 token（与示例 HAIC-...-RESECTION 一致）
SURGERY_TYPE_TOKEN = {
    "HAIC": "HAIC",
    "HAIC+TACE": "HAIC_TACE",
    "TACE": "TACE",
    "肝切除": "RESECTION",
    "肝移植": "TRANSPLANT",
    "消融": "ABLATION",
    "活检": "BIOPSY",
    "粒子植入": "PARTICLE",
    "其他手术": "OTHER_SURGERY",
}

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
from paths import *  # noqa: E402,F401  — workspace layout (see common/paths.py)
BASE_DIR = Path(WORKSPACE)          # data/ lives under the workspace


def tokenize_surgery_type(raw: object) -> str:
    if pd.isna(raw) or str(raw).strip() == "":
        return "UNKNOWN"
    s = str(raw).strip()
    return SURGERY_TYPE_TOKEN.get(s, f"OTHER_{s}")


def collapse_runs(tokens: list[str]) -> list[str]:
    out: list[str] = []
    for t in tokens:
        if not out or out[-1] != t:
            out.append(t)
    return out


def build_paths_for_patient(episodes: pd.DataFrame) -> tuple[str, str]:
    """返回 (path_episode, path_collapsed)。"""
    df = episodes.sort_values(["start_date", "episode_index"], kind="mergesort")
    tokens = [tokenize_surgery_type(x) for x in df["surgery_type"]]
    path_ep = "-".join(tokens)
    path_co = "-".join(collapse_runs(tokens))
    return path_ep, path_co


def main() -> None:
    ap = argparse.ArgumentParser(description="HAIC_alone 治疗路径统计")
    ap.add_argument(
        "--top",
        type=int,
        default=50,
        help="频数表保留前 N 条路径（其余归入 __OTHER__）",
    )
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=Path(RESULTS_DIR) / "treatment_paths",
        help="输出目录",
    )
    args = ap.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    ar_path = BASE_DIR / "data" / "analysis_ready.csv"
    tl_path = BASE_DIR / "data" / "00_treatment_timeline.csv"
    lab_path = BASE_DIR / "data" / "patient_treatment_sequence_labels.csv"

    ar = pd.read_csv(ar_path, usecols=["patient_id", "main_group"])
    alone_ids = ar.loc[ar["main_group"] == "HAIC_alone", "patient_id"].astype(str)
    alone_set = set(alone_ids)
    if len(alone_set) != 1119:
        print(f"[提示] HAIC_alone 人数为 {len(alone_set)}（若与 README 1119 不一致请核对数据版本）")

    tl = pd.read_csv(tl_path)
    tl["patient_id"] = tl["patient_id"].astype(str)
    tl = tl[tl["patient_id"].isin(alone_set)].copy()

    labels = pd.read_csv(lab_path, usecols=["patient_id", "sequence_pattern", "haic_count"])
    labels["patient_id"] = labels["patient_id"].astype(str)

    rows = []
    for pid, grp in tl.groupby("patient_id", sort=False):
        n_ep = len(grp)
        path_ep, path_co = build_paths_for_patient(grp)
        rows.append(
            {
                "patient_id": pid,
                "n_episodes": n_ep,
                "path_episode": path_ep,
                "path_collapsed": path_co,
            }
        )

    per_patient = pd.DataFrame(rows)
    per_patient = per_patient.merge(
        labels, on="patient_id", how="left", suffixes=("", "_label")
    )
    per_patient.insert(1, "main_group", "HAIC_alone")

    per_patient.to_csv(out_dir / "haic_alone_treatment_paths_per_patient.csv", index=False)

    def freq_table(series: pd.Series, top_n: int) -> pd.DataFrame:
        vc = series.value_counts()
        head = vc.head(top_n)
        tail = vc.iloc[top_n:].sum()
        out = head.reset_index()
        out.columns = ["path", "n_patients"]
        if tail > 0:
            out = pd.concat(
                [out, pd.DataFrame([{"path": "__OTHER__", "n_patients": int(tail)}])],
                ignore_index=True,
            )
        out["pct"] = (100 * out["n_patients"] / len(per_patient)).round(2)
        return out

    top = args.top
    freq_ep = freq_table(per_patient["path_episode"], top)
    freq_co = freq_table(per_patient["path_collapsed"], top)
    freq_ep.to_csv(out_dir / "haic_alone_path_frequency_by_episode.csv", index=False)
    freq_co.to_csv(out_dir / "haic_alone_path_frequency_collapsed.csv", index=False)

    # 原始完整频数（不做 top 截断，便于检索长尾）
    vc_full_ep = per_patient["path_episode"].value_counts().reset_index()
    vc_full_ep.columns = ["path", "n_patients"]
    vc_full_ep["pct"] = (100 * vc_full_ep["n_patients"] / len(per_patient)).round(4)
    vc_full_ep.to_csv(out_dir / "haic_alone_path_frequency_by_episode_full.csv", index=False)

    vc_full_co = per_patient["path_collapsed"].value_counts().reset_index()
    vc_full_co.columns = ["path", "n_patients"]
    vc_full_co["pct"] = (100 * vc_full_co["n_patients"] / len(per_patient)).round(4)
    vc_full_co.to_csv(out_dir / "haic_alone_path_frequency_collapsed_full.csv", index=False)

    print("HAIC_alone 患者数:", len(per_patient))
    print("输出目录:", out_dir)
    print("\n--- path_collapsed Top 15 ---")
    print(freq_co.head(15).to_string(index=False))
    print("\n--- path_episode Top 10 ---")
    print(freq_ep.head(10).to_string(index=False))


if __name__ == "__main__":
    main()
