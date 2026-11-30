#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""12_tf_receptor_network.py — 绘制定向 TF→受体网络与共表达模块点图。

输入：10 的上游 TF 汇总表、08 的共表达表。
输出：results/figures/ 下 PDF（矢量）和 PNG（600 dpi），以及网络边表。
筛选：衰老数据集每受体最多 3 个 TF，肥胖数据集每受体最多 2 个 TF；
      均要求至少 4 个细胞群支持，降低小细胞群偶然边的影响。
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

OUT = "results/figures"
TABLES = "results/tables"
os.makedirs(OUT, exist_ok=True)
POS = "#B65D5D"
NEG = "#547A9B"
TF_FILL = "#DCE9E5"
RECEPTOR_FILL = "#F3DFC0"
TEXT = "#263238"


def save(fig, stem):
    fig.savefig(f"{OUT}/{stem}.pdf", bbox_inches="tight")
    fig.savefig(f"{OUT}/{stem}.png", dpi=600, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {OUT}/{stem}.pdf and .png", flush=True)


def network_for_dataset(ds, top_n):
    source = f"{TABLES}/{ds}_upstream_TF_by_receptor.csv"
    df = pd.read_csv(source)
    df = df[df["n_clusters"] >= 4].copy()
    edges = (df.sort_values("mean_abs_coef", ascending=False)
               .groupby("receptor").head(top_n).copy())
    edges = edges.sort_values(["receptor", "mean_abs_coef"], ascending=[True, False])
    edges.to_csv(f"{TABLES}/{ds}_network_edges.csv", index=False)

    receptors = sorted(edges["receptor"].unique())
    tfs = sorted(edges["source"].unique())
    receptor_y = {r: i for i, r in enumerate(receptors)}
    # 按所连受体平均位置排列 TF，尽量减少跨线。
    tf_order = (edges.groupby("source")["receptor"]
                .apply(lambda s: np.mean([receptor_y[r] for r in s]))
                .sort_values().index.tolist())
    tf_y = {t: i * (max(len(receptors) - 1, 1) / max(len(tf_order) - 1, 1))
            for i, t in enumerate(tf_order)}
    max_coef = edges["mean_abs_coef"].max()
    max_clusters = edges["n_clusters"].max()

    height = max(7.0, 0.52 * max(len(tfs), len(receptors)) + 2.5)
    y_max = max(max(tf_y.values()), max(receptor_y.values()))
    fig, ax = plt.subplots(figsize=(13, height))
    ax.set_xlim(-0.38, 1.38)
    ax.set_ylim(-1.0, y_max + 1.0)
    ax.axis("off")

    for row in edges.itertuples():
        y0, y1 = tf_y[row.source], receptor_y[row.receptor]
        color = POS if row.mean_coef >= 0 else NEG
        width = 0.7 + 5.0 * row.mean_abs_coef / max_coef
        alpha = 0.35 + 0.60 * row.n_clusters / max_clusters
        rad = 0.08 if y1 >= y0 else -0.08
        arrow = FancyArrowPatch((0.06, y0), (0.94, y1),
                                arrowstyle="-|>", mutation_scale=9,
                                connectionstyle=f"arc3,rad={rad}",
                                linewidth=width, color=color, alpha=alpha,
                                zorder=1)
        ax.add_patch(arrow)

    for tf, y in tf_y.items():
        ax.scatter(0, y, s=250, color=TF_FILL, edgecolor="#477367",
                   linewidth=1.0, zorder=3)
        ax.text(-0.035, y, tf, ha="right", va="center", fontsize=9, color=TEXT)
    for receptor, y in receptor_y.items():
        box = FancyBboxPatch((0.965, y - 0.23), 0.07, 0.46,
                             boxstyle="round,pad=0.02,rounding_size=0.04",
                             facecolor=RECEPTOR_FILL, edgecolor="#A77332",
                             linewidth=1.0, zorder=3)
        ax.add_patch(box)
        ax.text(1.055, y, receptor, ha="left", va="center", fontsize=10,
                fontweight="bold", color=TEXT)

    ax.text(0, len(receptors) + 0.25, "Candidate upstream TF", ha="center",
            fontsize=12, fontweight="bold", color="#477367")
    ax.text(1, len(receptors) + 0.25, "Target receptor", ha="center",
            fontsize=12, fontweight="bold", color="#A77332")
    ax.set_title(f"{ds}: predicted TF → receptor regulatory network\n"
                 f"≥4 clusters; top {top_n} TFs per receptor",
                 fontsize=16, color=TEXT, pad=58)
    handles = [
        Line2D([0], [0], color=POS, lw=3, label="Positive mean coefficient"),
        Line2D([0], [0], color=NEG, lw=3, label="Negative mean coefficient"),
        Line2D([0], [0], color="white", marker="o", markerfacecolor=TF_FILL,
               markeredgecolor="#477367", markersize=10, label="Transcription factor"),
        Line2D([0], [0], color="white", marker="s", markerfacecolor=RECEPTOR_FILL,
               markeredgecolor="#A77332", markersize=10, label="Receptor"),
    ]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.055),
              ncol=2, frameon=False, fontsize=9)
    fig.text(0.5, 0.005,
             "Edge width: mean |ridge coefficient|; opacity: cluster support. "
             "Computational inference, not causal proof.",
             ha="center", fontsize=9, color="#59666B")
    save(fig, f"{ds}_TF_receptor_directed_network")


def coexpression_dotplots():
    panels = [
        ("GSE235529", "ROBO1"), ("GSE235529", "CHRNA7"),
        ("GSE235529", "NTRK3"), ("GSE176171_Hs", "NPY1R"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(15, 17))
    for ax, (ds, receptor) in zip(axes.ravel(), panels):
        path = f"{TABLES}/{ds}_coexpression_{receptor}.csv"
        df = pd.read_csv(path)
        df = df.sort_values("r", key=lambda s: s.abs(), ascending=False).head(15).copy()
        df = df.sort_values("r")
        sizes = 35 + 230 * df["detection"]
        norm = plt.Normalize(-0.6, 0.6)
        points = ax.scatter(df["r"], np.arange(len(df)), s=sizes, c=df["r"],
                            cmap="RdBu_r", norm=norm, edgecolor="white", linewidth=0.5)
        ax.set_yticks(np.arange(len(df)), df["gene"], fontsize=9)
        ax.axvline(0, color="#7B8589", lw=0.8, ls="--")
        ax.set_xlabel("Pearson r (log-normalized hub-cell expression)")
        ax.set_title(f"{receptor} — {ds}", fontsize=14, fontweight="bold", color=TEXT)
        ax.grid(axis="x", color="#E5E9EA", lw=0.6)
        ax.set_axisbelow(True)
        for spine in ["top", "right", "left"]:
            ax.spines[spine].set_visible(False)
        cbar = fig.colorbar(points, ax=ax, fraction=0.045, pad=0.03)
        cbar.set_label("Pearson r")
        for size, label in [(0.25, "25%"), (0.50, "50%"), (0.75, "75%")]:
            ax.scatter([], [], s=35 + 230 * size, facecolor="#A8B6BA",
                       edgecolor="white", label=label)
        ax.legend(title="Detection", loc="lower right", frameon=False, fontsize=8,
                  title_fontsize=8)
    fig.suptitle("Receptor-associated coexpression modules", fontsize=18,
                 fontweight="bold", color=TEXT, y=0.995)
    fig.text(0.5, 0.005,
             "Top 15 genes by |r| per receptor; BH-FDR < 0.05 and |r| > 0.3. "
             "Coexpression does not establish direct regulation.",
             ha="center", fontsize=10, color="#59666B")
    fig.tight_layout(rect=[0, 0.025, 1, 0.975])
    save(fig, "receptor_coexpression_module_dotplots")


for dataset, n in [("GSE235529", 3), ("GSE176171_Hs", 2)]:
    network_for_dataset(dataset, n)
coexpression_dotplots()
