#!/usr/bin/env Rscript
# =============================================================================
# 07a_export_celloracle.R — 为 CellOracle 导出 hub 细胞的原始 counts + 元数据
#
# 输出（供 scripts/python/07a_build_h5ad.py 组装成 h5ad）：
#   data/interim/celloracle/<ds>/matrix.mtx    稀疏 counts（基因 x 细胞）
#   data/interim/celloracle/<ds>/features.tsv  基因符号
#   data/interim/celloracle/<ds>/barcodes.tsv  细胞名
#   data/interim/celloracle/<ds>/obs.csv       seurat_clusters + 分组列
#   data/interim/celloracle/<ds>/umap.csv      UMAP 坐标
#
# 只导出 hub（ASPC/脂肪细胞区室）细胞：上游调控问题限定在受体高表达区室。
# Hs hub ~56k 细胞，为 GRN 计算可控，固定种子抽 25,000 个（235529 hub 全保留）。
# =============================================================================

suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
set.seed(42)
base_out <- "data/interim/celloracle"
dir.create(base_out, showWarnings = FALSE, recursive = TRUE)

jobs <- list(
  list(ds = "GSE235529",    max_cells = Inf),
  list(ds = "GSE176171_Hs", max_cells = 25000L)
)

for (j in jobs) {
  f <- file.path("data/interim", paste0(j$ds, "_annotated.rds"))
  if (!file.exists(f)) { message("skip ", j$ds); next }
  message("== export: ", j$ds)
  obj <- readRDS(f)
  obj <- tryCatch(JoinLayers(obj, assay = "RNA"), error = function(e) obj)
  DefaultAssay(obj) <- "RNA"
  stopifnot("hub_group 不存在，先跑 03" = "hub_group" %in% colnames(obj@meta.data))
  hub <- subset(obj, hub_group == "hub")
  if (ncol(hub) > j$max_cells) {
    hub <- subset(hub, cells = sample(colnames(hub), j$max_cells))
  }
  message("  hub cells exported: ", ncol(hub))

  d <- file.path(base_out, j$ds)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  counts <- GetAssayData(hub, assay = "RNA", layer = "counts")
  writeMM(counts, file.path(d, "matrix.mtx"))
  writeLines(rownames(counts), file.path(d, "features.tsv"))
  writeLines(colnames(counts), file.path(d, "barcodes.tsv"))

  md <- hub@meta.data
  keep_cols <- intersect(c("seurat_clusters", "age_group", "bmi_class",
                           "condition", "cell_type__custom"), colnames(md))
  obs <- data.frame(cell = colnames(hub), md[, keep_cols, drop = FALSE],
                    check.names = FALSE)
  write.csv(obs, file.path(d, "obs.csv"), row.names = FALSE)
  write.csv(data.frame(cell = colnames(hub), Embeddings(hub, "umap")),
            file.path(d, "umap.csv"), row.names = FALSE)

  rm(obj, hub, counts, md, obs); gc(verbose = FALSE)
  message("  done: ", d)
}
message("== all exports done")
