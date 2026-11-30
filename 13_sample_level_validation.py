#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""13_sample_level_validation.py — 供体级 pseudobulk 疾病验证图。

每个供体为独立观察单位：在 hub 细胞内汇总原始 counts，计算 log1p(CP10k)。
衰老供体由 GSE235529 原始 CSV 表头条码和 Seurat merge 后缀回溯；肥胖供体
由官方 cell_metadata.donor_id 对齐。每个供体至少 50 个 hub 细胞才纳入。

输出：
  <ds>_donor_pseudobulk.csv：供体 × 基因表达及分组、细胞数；
  <ds>_donor_gene_statistics.csv：Mann–Whitney 检验及 BH-FDR；
  <ds>_donor_pair_correlations.csv：总体及组内居中 Pearson 相关；
  results/figures/<ds>_donor_level_disease_validation.pdf/.png。

注意：供体级相关是探索性验证，不证明 TF→受体因果；Hs 合并 OAT/SAT 以避免
把同一供体的不同库位当作独立样本，剩余库位混杂需在正文中声明。
"""

import csv
import glob
import gzip
import os
import re
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "data/interim"
RAW = "data/raw"
TABLES = "results/tables"
FIGURES = "results/figures"
MIN_CELLS = 50
os.makedirs(TABLES, exist_ok=True)
os.makedirs(FIGURES, exist_ok=True)

PAIRS = {
    "GSE235529": [("MITF", "ROBO1"), ("TCF12", "NTRK3"),
                  ("TCF12", "CHRNA7"), ("GLI2", "RAMP1")],
    "GSE176171_Hs": [("ZEB1", "LEPR"), ("AR", "NPY1R"),
                     ("TCF12", "NRP1"), ("TWIST1", "NTRK2"),
                     ("PPARG", "RET")],
}
GROUPS = {
    "GSE235529": ("Young", "Old"),
    "GSE176171_Hs": ("lean", "obese"),
}
COLORS = {"Young": "#5B8E7D", "Old": "#C47F5A",
          "lean": "#5B8E7D", "obese": "#C47F5A"}


def attach_aging_donors(adata):
    """复原 Seurat merge 的 barcode_<文件序号> 与 BA 供体映射。"""
    files = sorted(glob.glob(os.path.join(
        RAW, "GSE235529", "extracted", "*_processed.csv.gz")))
    if len(files) != 20:
        raise ValueError(f"GSE235529 应有 20 个样本文件，实际 {len(files)}")
    mapping = {}
    for rank, path in enumerate(files, start=1):
        match = re.search(r"_(BA\d+)_processed\.csv\.gz$", os.path.basename(path))
        if not match:
            raise ValueError(f"无法识别供体：{path}")
        donor = match.group(1)
        with gzip.open(path, "rt", newline="") as handle:
            header = next(csv.reader(handle))
        for barcode in header[1:]:
            mapping[f"{barcode}_{rank}"] = donor
    adata.obs["donor"] = pd.Series(mapping).reindex(adata.obs_names)
    coverage = adata.obs["donor"].notna().mean()
    if coverage < 0.99:
        raise ValueError(f"GSE235529 供体匹配率仅 {coverage:.1%}，停止而非猜测")
    print(f"GSE235529 donor mapping: {coverage:.1%}", flush=True)
    return adata


def assign_obesity_donor_keys(meta):
    """Resolve reused source IDs while preserving repeated depots per individual."""
    required = {"donor_id", "organism_age", "bmi", "sex__ontology_label",
                "race__ontology_label"}
    missing = required - set(meta.columns)
    if missing:
        raise ValueError(f"Missing donor metadata columns: {sorted(missing)}")
    meta = meta.copy()
    # Official donor_id=TP01 is reused across distinct age/BMI fingerprints.
    conflict_ids = (meta.groupby("donor_id")["organism_age"].nunique()
                    .pipe(lambda s: s[s > 1]).index)
    meta["donor_key"] = meta["donor_id"].astype(str)
    conflict = meta["donor_id"].isin(conflict_ids)
    meta.loc[conflict, "donor_key"] = (
        meta.loc[conflict, "donor_id"].astype(str) + "_" +
        meta.loc[conflict, "organism_age"].astype(str) + "y_BMI" +
        meta.loc[conflict, "bmi"].astype(str))
    attributes = ["organism_age", "bmi", "sex__ontology_label", "race__ontology_label"]
    if meta.groupby("donor_key")[attributes].nunique().max().max() != 1:
        raise ValueError("donor_key still has conflicting individual attributes")
    return meta


def attach_obesity_donors(adata):
    path = os.path.join(RAW, "GSE176171", "GSE176171_cell_metadata.tsv.gz")
    meta = pd.read_csv(path, sep="\t", usecols=[
        "cell_id", "donor_id", "depot__ontology_label", "sex__ontology_label",
        "race__ontology_label", "organism_age", "bmi"], low_memory=False)
    meta = assign_obesity_donor_keys(meta)
    meta = meta.drop_duplicates("cell_id").set_index("cell_id")
    aligned = meta.reindex(adata.obs_names)
    adata.obs["donor"] = aligned["donor_key"].to_numpy()
    adata.obs["depot"] = aligned["depot__ontology_label"].to_numpy()
    adata.obs["sex"] = aligned["sex__ontology_label"].to_numpy()
    adata.obs["bmi"] = aligned["bmi"].to_numpy()
    coverage = adata.obs["donor"].notna().mean()
    if coverage < 0.99:
        raise ValueError(f"GSE176171_Hs 供体匹配率仅 {coverage:.1%}，停止而非猜测")
    print(f"GSE176171_Hs donor mapping: {coverage:.1%}", flush=True)
    return adata


def donor_pseudobulk(adata, ds, genes):
    rows = []
    X = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
    var_index = {gene: i for i, gene in enumerate(adata.var_names)}
    missing = sorted(set(genes) - set(var_index))
    if missing:
        raise ValueError(f"{ds} 缺少目标基因：{missing}")
    group_col = "age_group" if ds == "GSE235529" else "bmi_class"
    for donor, positions in adata.obs.groupby("donor").indices.items():
        positions = np.asarray(positions)
        if len(positions) < MIN_CELLS:
            continue
        groups = adata.obs.iloc[positions][group_col].dropna().astype(str).unique()
        if len(groups) != 1:
            raise ValueError(f"{ds}/{donor} 分组不唯一：{groups}")
        totals = np.asarray(X[positions].sum(axis=0)).ravel()
        expression = np.log1p(totals / max(totals.sum(), 1) * 1e4)
        row = {"donor": donor, "group": groups[0], "n_hub_cells": len(positions)}
        row.update({gene: expression[var_index[gene]] for gene in genes})
        if ds == "GSE176171_Hs":
            row["n_depots"] = adata.obs.iloc[positions]["depot"].nunique()
            row["bmi"] = pd.to_numeric(adata.obs.iloc[positions]["bmi"], errors="coerce").mean()
        rows.append(row)
    result = pd.DataFrame(rows)
    low_n, high_n = GROUPS[ds]
    result = result[result["group"].isin([low_n, high_n])].copy()
    result["group"] = pd.Categorical(result["group"], [low_n, high_n], ordered=True)
    result = result.sort_values(["group", "donor"])
    print(ds, "donor counts:", result.groupby("group", observed=True)["donor"].nunique().to_dict(),
          "; cells per donor:", result.groupby("donor")["n_hub_cells"].sum().describe().round(1).to_dict(),
          flush=True)
    return result


def gene_statistics(pb, ds, genes):
    low_n, high_n = GROUPS[ds]
    rows = []
    for gene in genes:
        low = pb.loc[pb["group"] == low_n, gene].astype(float).to_numpy()
        high = pb.loc[pb["group"] == high_n, gene].astype(float).to_numpy()
        test = stats.mannwhitneyu(high, low, alternative="two-sided")
        rows.append({"gene": gene, "group_low": low_n, "group_high": high_n,
                     "n_low": len(low), "n_high": len(high),
                     "mean_low": low.mean(), "mean_high": high.mean(),
                     "delta_mean_logCP10k": high.mean() - low.mean(),
                     "p_mann_whitney": test.pvalue})
    out = pd.DataFrame(rows)
    out["p_adj_bh"] = multipletests(out["p_mann_whitney"], method="fdr_bh")[1]
    return out


def pair_statistics(pb, ds, pairs):
    low_n, high_n = GROUPS[ds]
    pb = pb[pb["group"].isin([low_n, high_n])]
    rows = []
    for tf, receptor in pairs:
        x = pb[tf].astype(float).to_numpy()
        y = pb[receptor].astype(float).to_numpy()
        overall_r, overall_p = stats.pearsonr(x, y)
        group_means_x = pb.groupby("group", observed=True)[tf].transform("mean").to_numpy()
        group_means_y = pb.groupby("group", observed=True)[receptor].transform("mean").to_numpy()
        centered_r, centered_p = stats.pearsonr(x - group_means_x, y - group_means_y)
        rows.append({"tf": tf, "receptor": receptor, "n_donors": len(pb),
                     "r_overall": overall_r, "p_overall": overall_p,
                     "r_group_centered": centered_r, "p_group_centered": centered_p})
    out = pd.DataFrame(rows)
    out["p_adj_bh_overall"] = multipletests(out["p_overall"], method="fdr_bh")[1]
    out["p_adj_bh_group_centered"] = multipletests(out["p_group_centered"], method="fdr_bh")[1]
    return out


def grouped_expression_plot(ax, pb, gene, stats_df, ds):
    low_n, high_n = GROUPS[ds]
    data = [pb.loc[pb["group"] == g, gene].astype(float).to_numpy() for g in [low_n, high_n]]
    box = ax.boxplot(data, positions=[0, 1], widths=0.45, patch_artist=True,
                     showfliers=False, medianprops={"color": "#263238", "lw": 1.3},
                     whiskerprops={"color": "#6C777B"}, capprops={"color": "#6C777B"})
    for patch, group in zip(box["boxes"], [low_n, high_n]):
        patch.set_facecolor(COLORS[group]); patch.set_alpha(0.28); patch.set_edgecolor(COLORS[group])
    rng = np.random.default_rng(42)
    for i, (group, values) in enumerate(zip([low_n, high_n], data)):
        jitter = rng.uniform(-0.09, 0.09, len(values))
        ax.scatter(np.full(len(values), i) + jitter, values, s=34,
                   color=COLORS[group], alpha=0.85, edgecolor="white", linewidth=0.4, zorder=3)
    row = stats_df[stats_df["gene"] == gene].iloc[0]
    ax.set_xticks([0, 1], [f"{low_n}\nn={len(data[0])}", f"{high_n}\nn={len(data[1])}"])
    ax.set_title(gene, fontsize=12, fontweight="bold")
    ax.set_ylabel("Donor log1p(CP10k)")
    ax.text(0.5, 0.98, f"MW P={row.p_mann_whitney:.3g}; FDR={row.p_adj_bh:.3g}",
            transform=ax.transAxes, ha="center", va="top", fontsize=8, color="#4F5B60")
    ax.grid(axis="y", color="#E7EBEC", lw=0.6); ax.set_axisbelow(True)


def correlation_plot(ax, pb, tf, receptor, pair_stats, ds):
    low_n, high_n = GROUPS[ds]
    for group in [low_n, high_n]:
        subset = pb[pb["group"] == group]
        ax.scatter(subset[tf], subset[receptor], s=46, color=COLORS[group],
                   alpha=0.85, edgecolor="white", linewidth=0.5, label=group)
    x = pb[tf].astype(float).to_numpy(); y = pb[receptor].astype(float).to_numpy()
    if np.std(x) > 0 and np.std(y) > 0:
        slope, intercept = np.polyfit(x, y, 1)
        grid = np.linspace(x.min(), x.max(), 100)
        ax.plot(grid, slope * grid + intercept, color="#59666B", lw=1.1, ls="--")
    row = pair_stats[(pair_stats.tf == tf) & (pair_stats.receptor == receptor)].iloc[0]
    ax.set_title(f"{tf} → {receptor}", fontsize=12, fontweight="bold")
    ax.set_xlabel(f"{tf} donor log1p(CP10k)")
    ax.set_ylabel(f"{receptor} donor log1p(CP10k)")
    ax.text(0.03, 0.97,
            f"overall r={row.r_overall:.2f}, P={row.p_overall:.3g}\n"
            f"group-centered r={row.r_group_centered:.2f}, P={row.p_group_centered:.3g}",
            transform=ax.transAxes, ha="left", va="top", fontsize=8, color="#4F5B60")
    ax.grid(color="#E7EBEC", lw=0.6); ax.set_axisbelow(True)


def run_dataset(ds):
    adata = sc.read_h5ad(f"{ROOT}/{ds}_celloracle.h5ad")
    adata = attach_aging_donors(adata) if ds == "GSE235529" else attach_obesity_donors(adata)
    pairs = PAIRS[ds]
    genes = list(dict.fromkeys([gene for pair in pairs for gene in pair]))
    pb = donor_pseudobulk(adata, ds, genes)
    stats_df = gene_statistics(pb, ds, genes)
    pair_df = pair_statistics(pb, ds, pairs)
    pb.to_csv(f"{TABLES}/{ds}_donor_pseudobulk.csv", index=False)
    stats_df.to_csv(f"{TABLES}/{ds}_donor_gene_statistics.csv", index=False)
    pair_df.to_csv(f"{TABLES}/{ds}_donor_pair_correlations.csv", index=False)

    nrows = len(pairs)
    fig, axes = plt.subplots(nrows, 3, figsize=(16, 4.4 * nrows), squeeze=False)
    for i, (tf, receptor) in enumerate(pairs):
        grouped_expression_plot(axes[i, 0], pb, receptor, stats_df, ds)
        grouped_expression_plot(axes[i, 1], pb, tf, stats_df, ds)
        correlation_plot(axes[i, 2], pb, tf, receptor, pair_df, ds)
    handles = [plt.Line2D([0], [0], marker="o", color="white", markerfacecolor=COLORS[g],
                          markersize=8, label=g) for g in GROUPS[ds]]
    fig.legend(handles=handles, loc="upper right", frameon=False, ncol=2)
    fig.suptitle(f"{ds}: donor-level disease validation of TF–receptor pairs",
                 fontsize=17, fontweight="bold", y=0.997)
    fig.text(0.5, 0.004,
             f"One point = one donor (≥{MIN_CELLS} hub cells). MW: two-sided Mann–Whitney; "
             "FDR across displayed genes. Correlations are exploratory, not causal.",
             ha="center", fontsize=9, color="#59666B")
    fig.tight_layout(rect=[0, 0.015, 1, 0.985])
    stem = f"{FIGURES}/{ds}_donor_level_disease_validation"
    fig.savefig(stem + ".pdf", bbox_inches="tight")
    fig.savefig(stem + ".png", dpi=600, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {stem}.pdf and .png", flush=True)
    print(pair_df.to_string(index=False), flush=True)


def main():
    for dataset in PAIRS:
        run_dataset(dataset)


if __name__ == "__main__":
    main()
