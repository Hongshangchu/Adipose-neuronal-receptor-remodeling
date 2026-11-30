#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""07_celloracle_grn.py — CellOracle 0.20：推断目标受体的上游 TF。

输入：data/interim/<ds>_celloracle.h5ad（07a 生成，hub 细胞原始 counts）。
输出：results/tables/<ds>_celloracle_upstream_<receptor>.csv；每行是一个
      cluster 内通过筛选的 TF→受体边，并保留 coef/coef_abs/p/cluster。
检查点：data/interim/<ds>.celloracle.links；存在时默认读取，设 RECOMPUTE_GRN=1
        可强制重算。

方法：2000 个高变基因 ∪ base-GRN 中检出的全部 TF ∪ 目标受体；仅分析至少
      200 个 hub 细胞的 cluster，避免小样本回归。KNN=200，bagging ridge
      alpha=10、bagging_number=20，p<=0.001，每 cluster 每批目标受体最多
      保留 20000 条边。CellOracle 是 motif+表达计算推断，不是因果证明。
"""

import os
import sys

# 仅 Windows 需要兼容垫片；WSL/Linux 使用正常 Linux 依赖，不能加载这些占位模块。
if os.name == "nt":
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "compat"))

import pandas as pd
import scanpy as sc
import celloracle as co
from celloracle.data import load_human_promoter_base_GRN
from celloracle.network_analysis.links_object import load_links

TARGETS = {
    "GSE235529": ["RAMP1", "CHRNA7", "PLXNA1", "ROBO1", "NTRK3"],
    "GSE176171_Hs": ["P2RX7", "RET", "TACR1", "NRP1", "NTRK1", "NTRK2",
                     "CNR1", "NPY1R", "LEPR"],
}
MIN_CELLS_PER_CLUSTER = 200
N_HVG = 2000
N_JOBS = 4


def select_grn_genes(adata, base_grn, targets, n_hvg=N_HVG):
    """用临时归一化副本选 HVG，返回仍含原始 counts 的 AnnData 子集。"""
    raw_counts = adata.X.copy()
    try:
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        sc.pp.highly_variable_genes(adata, flavor="seurat",
                                    n_top_genes=min(n_hvg, adata.n_vars))
        hvg = set(adata.var_names[adata.var["highly_variable"]])
    finally:
        adata.X = raw_counts

    tfs = set(adata.var_names.intersection(base_grn.columns))
    receptors = set(targets).intersection(adata.var_names)
    missing = sorted(set(targets) - set(adata.var_names))
    if missing:
        print(f"  [warn] 目标受体不在表达矩阵：{missing}", flush=True)
    base_grn_targets = set(base_grn["gene_short_name"]) if "gene_short_name" in base_grn else set(base_grn.index)
    not_in_base_grn = sorted(receptors - base_grn_targets)
    if not_in_base_grn:
        print(f"  [warn] 目标受体不在 promoter base-GRN：{not_in_base_grn}", flush=True)
    keep = sorted(hvg | tfs | receptors)
    print(f"  GRN genes={len(keep)} (HVG={len(hvg)}, TF={len(tfs)}, "
          f"targets={len(receptors)})", flush=True)
    return adata[:, keep].copy()


def filtered_edges(links, targets):
    """将 CellOracle 0.20 的 filtered_links 字典整理成长表。"""
    frames = []
    for cluster, df in links.filtered_links.items():
        if df.empty:
            continue
        tmp = df.copy()
        tmp["cluster"] = str(cluster)
        frames.append(tmp)
    if not frames:
        return pd.DataFrame(columns=["source", "target", "coef_mean", "coef_abs",
                                     "p", "cluster"])
    return pd.concat(frames, ignore_index=True)


def main():
    os.makedirs("results/tables", exist_ok=True)
    os.makedirs("data/interim", exist_ok=True)
    base_grn = load_human_promoter_base_GRN(version="hg38_gimmemotifsv5_fpr2")
    print(f"base GRN: {base_grn.shape[0]} targets x {base_grn.shape[1]} TFs", flush=True)

    for prefix, targets in TARGETS.items():
        h5ad = f"data/interim/{prefix}_celloracle.h5ad"
        if not os.path.exists(h5ad):
            print(f"[skip] {h5ad} 不存在；先运行 07a", flush=True)
            continue
        print(f"\n== CellOracle: {prefix} ==", flush=True)
        checkpoint = f"data/interim/{prefix}.celloracle.links"
        if os.path.exists(checkpoint) and os.environ.get("RECOMPUTE_GRN") != "1":
            print(f"  加载检查点：{checkpoint}", flush=True)
            links = load_links(checkpoint)
        else:
            adata = sc.read_h5ad(h5ad)
            n_input = adata.n_obs
            cluster_sizes = adata.obs["seurat_clusters"].value_counts()
            keep_clusters = cluster_sizes[cluster_sizes >= MIN_CELLS_PER_CLUSTER].index
            excluded = cluster_sizes[cluster_sizes < MIN_CELLS_PER_CLUSTER].to_dict()
            adata = adata[adata.obs["seurat_clusters"].isin(keep_clusters)].copy()
            print(f"  cells={adata.n_obs}/{n_input}; clusters={len(keep_clusters)}; "
                  f"excluded_small_clusters={excluded}", flush=True)
            adata = select_grn_genes(adata, base_grn, targets)

            oracle = co.Oracle()
            oracle.import_anndata_as_raw_count(
                adata, cluster_column_name="seurat_clusters", embedding_name="X_umap")
            oracle.import_TF_data(TF_info_matrix=base_grn)
            oracle.perform_PCA(n_components=30)
            oracle.knn_imputation(k=min(200, adata.n_obs - 1), n_pca_dims=30,
                                  n_jobs=N_JOBS)
            # 0.20 参数为 cluster_name_for_GRN_unit；None 即按 seurat_clusters 分群。
            links = oracle.get_links(cluster_name_for_GRN_unit=None, test_mode=False,
                                     alpha=10, bagging_number=20, verbose_level=2,
                                     model_method="bagging_ridge", n_jobs=N_JOBS)
            links.to_hdf5(checkpoint)
            print(f"  已保存检查点：{checkpoint}", flush=True)
            del oracle, adata

        # 先限定目标受体，再按 p 和边数筛选；避免全转录组边数阈值挤掉受体。
        links.filter_links(p=0.001, weight="coef_abs", threshold_number=20000,
                           genelist_target=targets)
        edges = filtered_edges(links, targets)
        for receptor in targets:
            df = edges[edges["target"] == receptor].copy()
            if not df.empty:
                df = df.sort_values(["cluster", "coef_abs"], ascending=[True, False])
            out = f"results/tables/{prefix}_celloracle_upstream_{receptor}.csv"
            df.to_csv(out, index=False)
            print(f"  {receptor}: {len(df)} edges, {df['source'].nunique()} TFs, "
                  f"{df['cluster'].nunique()} clusters -> {out}", flush=True)
        del links, edges


if __name__ == "__main__":
    main()
