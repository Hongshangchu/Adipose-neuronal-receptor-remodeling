#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
08_coexpression.py — 目标受体共表达模块 + receptor-high vs low DE
（骨膜篇一致：Pearson, |r| > 0.3, BH-FDR；补充非 TF 的上游/协同伙伴）

与 CellOracle 互补：CellOracle 只给 TF→target；本脚本给出全部基因与目标受体
在 hub（ASPC/脂肪细胞）细胞内的共表达关系，以及受体高/低表达细胞的 DE。

输入：data/interim/<ds>_celloracle.h5ad（07a 导出的 hub 细胞原始 counts）。
      本脚本内部做 normalize_total(1e4) + log1p 后再算相关/DE。
实现：稀疏矩阵向量化 Pearson（不做 toarray()，24k x 56k 也不会爆内存）；
      p 值用 t 分布精确计算（t = r*sqrt((n-2)/(1-r^2)), df = n-2）。
声明：|r| > 0.3 为探索性阈值，与骨膜篇 Limitations 一致。
"""

import sys
import yaml
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
from scipy.stats import t as t_dist
from statsmodels.stats.multitest import multipletests

TARGETS = {
    "GSE235529":    ["RAMP1", "CHRNA7", "PLXNA1", "ROBO1", "NTRK3"],
    "GSE176171_Hs": ["P2RX7", "RET", "TACR1", "NRP1", "NTRK1", "NTRK2",
                     "CNR1", "NPY1R", "LEPR"],
}


def sparse_pearson_vs_target(X: sp.csr_matrix, y: np.ndarray):
    """X: cells x genes（log1p 归一化后，csr）；y: 目标受体表达（dense）。
    返回每基因的 r 向量（不稠密化 X）。"""
    n = X.shape[0]
    y = y - y.mean()
    y_ss = np.sqrt((y ** 2).sum())
    sum_x = np.asarray(X.sum(axis=0)).ravel()
    sum_x2 = np.asarray(X.multiply(X).sum(axis=0)).ravel()
    sum_xy = np.asarray(X.T @ y).ravel()          # 稀疏 matvec，唯一重计算
    cov = sum_xy                                   # y 已居中
    sd_x = np.sqrt(np.maximum(sum_x2 - sum_x ** 2 / n, 1e-12))
    r = cov / (sd_x * y_ss + 1e-12)
    return np.clip(r, -1, 1)


def coexpression(adata: sc.AnnData, target: str, r_thr: float) -> pd.DataFrame:
    genes = adata.var_names.to_numpy()
    if target not in genes:
        print(f"  [skip] {target} not in var_names", flush=True)
        return pd.DataFrame()
    X = adata.X.tocsr() if not sp.issparse(adata.X) else adata.X.tocsr()
    y = np.asarray(X[:, genes == target].todense()).ravel()
    det = np.asarray((X > 0).sum(axis=0)).ravel() / X.shape[0]
    r = sparse_pearson_vs_target(X, y)
    n = X.shape[0]
    t_stat = r * np.sqrt((n - 2) / np.maximum(1 - r ** 2, 1e-12))
    p = 2 * t_dist.sf(np.abs(t_stat), df=n - 2)
    df = pd.DataFrame({"gene": genes, "r": r, "p": p, "detection": det})
    df = df[(df["gene"] != target) & (df["detection"] >= 0.01)]
    df["p_adj_bh"] = multipletests(df["p"].fillna(1), method="fdr_bh")[1]
    df["target"] = target
    return df[(df["r"].abs() > r_thr) & (df["p_adj_bh"] < 0.05)].sort_values(
        "r", key=abs, ascending=False)


def high_vs_low_de(adata: sc.AnnData, target: str) -> pd.DataFrame:
    v = np.asarray(adata[:, target].X.todense()).ravel()
    med = np.median(v[v > 0]) if (v > 0).any() else 0
    adata.obs["target_level"] = np.where(v >= med, "high", "low")
    sc.tl.rank_genes_groups(adata, groupby="target_level", groups=["high"],
                            reference="low", method="wilcoxon")
    df = sc.get.rank_genes_groups_df(adata, group="high")
    df["target"] = target
    return df


def main(config_path: str = "config/config.yaml"):
    cfg = yaml.safe_load(open(config_path, encoding="utf-8"))
    r_thr = cfg["coexpression"]["r_threshold"]
    for prefix, targets in TARGETS.items():
        h5ad = f"data/interim/{prefix}_celloracle.h5ad"
        try:
            adata = sc.read_h5ad(h5ad)
        except (OSError, FileNotFoundError):
            print(f"[skip] {h5ad} not found", flush=True)
            continue
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        for t in targets:
            print(f"[coexpr] {prefix} :: {t}", flush=True)
            co = coexpression(adata, t, r_thr)
            co.to_csv(f"results/tables/{prefix}_coexpression_{t}.csv", index=False)
            print(f"    coexpressed genes (|r|>{r_thr}, FDR<0.05): {len(co)}", flush=True)
            try:
                de = high_vs_low_de(adata, t)
                de.to_csv(f"results/tables/{prefix}_DE_{t}high_vs_low.csv", index=False)
            except Exception as e:  # noqa: BLE001
                print(f"  [warn] high/low DE failed for {t}: {e}", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
