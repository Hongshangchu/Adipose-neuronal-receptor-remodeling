#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""07a_build_h5ad.py — 把 07a_export_celloracle.R 的导出组装成 CellOracle 输入 h5ad。"""
import os
import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp
import anndata as ad

BASE = "data/interim/celloracle"
DATASETS = ["GSE235529", "GSE176171_Hs"]

for ds in DATASETS:
    d = os.path.join(BASE, ds)
    if not os.path.isdir(d):
        print(f"[skip] {d} not found")
        continue
    print(f"[build] {ds}")
    mat = sio.mmread(os.path.join(d, "matrix.mtx"))  # genes x cells
    X = sp.csr_matrix(mat.T)                          # cells x genes
    genes = pd.read_csv(os.path.join(d, "features.tsv"), header=None)[0].astype(str)
    cells = pd.read_csv(os.path.join(d, "barcodes.tsv"), header=None)[0].astype(str)
    obs = pd.read_csv(os.path.join(d, "obs.csv"), index_col="cell")
    obs = obs.loc[cells]
    obs["seurat_clusters"] = obs["seurat_clusters"].astype(str)
    umap = pd.read_csv(os.path.join(d, "umap.csv"), index_col="cell").loc[cells]

    adata = ad.AnnData(X=X, obs=obs,
                       var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    adata.obsm["X_umap"] = umap.to_numpy(dtype=np.float32)
    adata.var_names_make_unique()
    out = f"data/interim/{ds}_celloracle.h5ad"
    adata.write_h5ad(out, compression="gzip")
    print(f"  wrote {out}: {adata.n_obs} cells x {adata.n_vars} genes")
