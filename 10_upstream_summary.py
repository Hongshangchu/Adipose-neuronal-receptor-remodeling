#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""10_upstream_summary.py — 汇总 07 的 cluster 级 CellOracle 边。

输出：
  <ds>_upstream_TF_by_receptor.csv：每受体 Top20 个不重复 TF；按跨 cluster
      平均 |coef| 排序，并保留支持 cluster 数、系数方向和最小 p 值。
  <ds>_upstream_TF_shared.csv：跨受体共享 TF；按调控受体数排序。
CellOracle 是计算推断；这些表用于候选优先级，不作为因果验证。
"""

import glob
import os
import pandas as pd

DATASETS = ["GSE235529", "GSE176171_Hs"]

for ds in DATASETS:
    files = sorted(glob.glob(f"results/tables/{ds}_celloracle_upstream_*.csv"))
    if not files:
        print(f"[skip] {ds}: no CellOracle tables", flush=True)
        continue
    frames = []
    for path in files:
        df = pd.read_csv(path)
        if df.empty:
            continue
        df["receptor"] = os.path.basename(path).replace(
            f"{ds}_celloracle_upstream_", "").replace(".csv", "")
        frames.append(df)
    if not frames:
        print(f"[skip] {ds}: all tables empty", flush=True)
        continue

    edges = pd.concat(frames, ignore_index=True)
    required = {"source", "target", "coef_mean", "coef_abs", "p", "cluster", "receptor"}
    missing = required - set(edges.columns)
    if missing:
        raise ValueError(f"{ds}: 缺少列 {sorted(missing)}；请使用当前版 07 重新生成")
    edges["abs_coef"] = edges["coef_abs"].abs()

    # 先折叠 cluster 内重复边，确保 Top20 是 20 个不同 TF，而不是同一 TF 的 20 行。
    by_tf = (edges.groupby(["receptor", "source"], as_index=False)
             .agg(n_clusters=("cluster", "nunique"),
                  clusters=("cluster", lambda s: ";".join(sorted(set(s.astype(str))))),
                  mean_coef=("coef_mean", "mean"),
                  mean_abs_coef=("abs_coef", "mean"),
                  max_abs_coef=("abs_coef", "max"),
                  min_p=("p", "min"),
                  n_positive=("coef_mean", lambda s: int((s > 0).sum())),
                  n_negative=("coef_mean", lambda s: int((s < 0).sum()))))
    top = (by_tf.sort_values("mean_abs_coef", ascending=False)
           .groupby("receptor").head(20)
           .sort_values(["receptor", "mean_abs_coef"], ascending=[True, False]))
    top_path = f"results/tables/{ds}_upstream_TF_by_receptor.csv"
    top.to_csv(top_path, index=False)

    shared = (by_tf.groupby("source", as_index=False)
              .agg(n_receptors=("receptor", "nunique"),
                   receptors=("receptor", lambda s: ";".join(sorted(set(s)))),
                   total_cluster_support=("n_clusters", "sum"),
                   mean_abs_coef=("mean_abs_coef", "mean"),
                   max_abs_coef=("max_abs_coef", "max"))
              .sort_values(["n_receptors", "total_cluster_support", "mean_abs_coef"],
                           ascending=False))
    shared_path = f"results/tables/{ds}_upstream_TF_shared.csv"
    shared.to_csv(shared_path, index=False)
    print(f"\n[{ds}] receptors={edges['receptor'].nunique()} "
          f"TFs={edges['source'].nunique()} edges={len(edges)}", flush=True)
    print(shared.head(10).to_string(index=False), flush=True)
    print(f"wrote {top_path}\nwrote {shared_path}", flush=True)
