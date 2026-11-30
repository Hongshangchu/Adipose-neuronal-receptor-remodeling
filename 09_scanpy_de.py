#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
09_scanpy_de.py — 正式差异表达（骨膜篇一致：Wilcoxon rank-sum + BH-FDR）

由 R 端导出的 .h5ad 或 10X 目录读取，对指定分组做细胞级 DE。
声明（与骨膜篇 Limitations 一致）：同一样本来源的细胞不是独立生物学重复，
结果以 log1p(mean counts per 10,000 + 1) 报告，属探索性而非确证性推断。
"""

import sys
import yaml
import numpy as np
import pandas as pd
import scanpy as sc
from statsmodels.stats.multitest import multipletests


def load_h5ad(path: str) -> sc.AnnData:
    adata = sc.read_h5ad(path)
    return adata


def run_de(adata: sc.AnnData, group_col: str, ident1: str, ident2: str,
           min_pct: float = 0.1) -> pd.DataFrame:
    mask = adata.obs[group_col].isin([ident1, ident2])
    sub = adata[mask].copy()
    sc.tl.rank_genes_groups(sub, groupby=group_col, groups=[ident1],
                            reference=ident2, method="wilcoxon",
                            pts=True, log_transformed=True)
    res = sub.uns["rank_genes_names"].tolist()
    df = sc.get.rank_genes_groups_df(sub, group=ident1)
    df["pvals_adj_bh"] = multipletests(df["pvals"].fillna(1), method="fdr_bh")[1]
    df["comparison"] = f"{ident1}_vs_{ident2}"
    df["mean_log1p"] = np.log1p(
        pd.Series(np.asarray(sub[:, df["names"].values].X.mean(axis=0)).ravel(),
                  index=df["names"].values))
    return df.sort_values("pvals_adj_bh")


def main(config_path: str = "config/config.yaml"):
    cfg = yaml.safe_load(open(config_path))
    jobs = [
        # (h5ad_input, group_col, ident1, ident2, out_prefix)
        ("data/interim/GSE235529_de.h5ad", "age_group", "Old", "Young", "GSE235529_Old_vs_Young"),
        ("data/interim/GSE176171_Mm_de.h5ad", "diet", "HFD", "Chow", "GSE176171_Mm_HFD_vs_Chow"),
    ]
    for h5ad, gcol, i1, i2, prefix in jobs:
        try:
            adata = load_h5ad(h5ad)
        except (OSError, FileNotFoundError):
            print(f"[skip] {h5ad} not found — export from R with SeuratDisk::SaveH5Seurat/as.anndata first")
            continue
        print(f"[DE] {prefix}")
        df = run_de(adata, gcol, i1, i2, min_pct=cfg["de"]["min_pct"])
        df.to_csv(f"results/tables/{prefix}_scanpy_wilcoxon.csv", index=False)
        # volcano 标注阈值（骨膜篇：FDR 0.05 & |log2FC| 1）
        sig = df[(df["pvals_adj_bh"] < cfg["de"]["fdr"]) &
                 (df["logfoldchanges"].abs() >= cfg["de"]["log2fc"])]
        sig.to_csv(f"results/tables/{prefix}_significant.csv", index=False)
        print(f"  wrote {len(df)} genes, {len(sig)} significant (FDR<0.05, |log2FC|>=1)")


if __name__ == "__main__":
    main(*sys.argv[1:])
