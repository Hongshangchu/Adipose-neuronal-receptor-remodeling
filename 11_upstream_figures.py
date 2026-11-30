#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""11_upstream_figures.py — 根据 10 的汇总表绘制 TF×受体热图。

运行顺序：07 → 10 → 11。输出 PDF（矢量）和 PNG（600 dpi）。
颜色为跨 cluster 平均回归系数；仅用于展示计算推断，不表示因果方向已验证。
"""

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

DATASETS = ["GSE235529", "GSE176171_Hs"]
os.makedirs("results/figures", exist_ok=True)

for ds in DATASETS:
    path = f"results/tables/{ds}_upstream_TF_by_receptor.csv"
    if not os.path.exists(path):
        print(f"[skip] {path} not found; run 10 first", flush=True)
        continue
    df = pd.read_csv(path)
    if df.empty:
        print(f"[skip] {ds}: empty summary", flush=True)
        continue

    # 每个受体保留 Top20；全图再按所有受体中的最大 |coef| 选 25 个 TF。
    keep = (df.groupby("source")["max_abs_coef"].max().nlargest(25).index)
    plot_df = df[df["source"].isin(keep)]
    mat = plot_df.pivot_table(index="source", columns="receptor",
                              values="mean_coef", aggfunc="mean")
    support = plot_df.pivot_table(index="source", columns="receptor",
                                  values="n_clusters", aggfunc="max")
    order = df[df["source"].isin(mat.index)].groupby("source")["max_abs_coef"].max()
    mat = mat.loc[order.sort_values(ascending=False).index]
    support = support.reindex(index=mat.index, columns=mat.columns)

    height = max(5.0, 0.30 * len(mat) + 1.8)
    width = max(6.0, 1.05 * len(mat.columns) + 3.0)
    fig, ax = plt.subplots(figsize=(width, height))
    sns.heatmap(mat, cmap="vlag", center=0, linewidths=0.4, linecolor="white",
                cbar_kws={"label": "Mean ridge coefficient across clusters"}, ax=ax)
    ax.set_title(f"{ds}: predicted upstream TF–receptor regulation")
    ax.set_xlabel("Target receptor")
    ax.set_ylabel("Candidate upstream TF")

    # 在单元格标注支持 cluster 数，避免只展示系数而丢失重复性信息。
    for i, tf in enumerate(mat.index):
        for j, receptor in enumerate(mat.columns):
            value = support.loc[tf, receptor]
            if pd.notna(value):
                ax.text(j + 0.5, i + 0.82, f"n={int(value)}", ha="center", va="center",
                        fontsize=6, color="black", alpha=0.75)
    fig.tight_layout()
    base = f"results/figures/{ds}_upstream_TF_receptor_heatmap"
    fig.savefig(base + ".pdf", bbox_inches="tight")
    fig.savefig(base + ".png", dpi=600, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {base}.pdf and {base}.png", flush=True)
