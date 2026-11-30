#!/usr/bin/env Rscript
# =============================================================================
# 06_figures_main.R — 主数据集 QC 与受体优先级图版
# Fig A: UMAP（分组上色）；Fig B: 细胞类型注释；
# Fig C: 标志基因 feature plots；Fig D: 分组细胞比例堆叠图；
# Fig E/F: 枢纽细胞受体均值表达/检出率；Fig G: 受体复合评分排序；
# Fig H: 榜首受体跨细胞类型×分组热图。
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(yaml); library(ggplot2)
})
cfg <- read_yaml("config/config.yaml")
out <- "data/interim"
fig <- "results/figures"; dir.create(fig, showWarnings = FALSE, recursive = TRUE)

for (name in c("GSE235529", "GSE176171_Hs")) {
  f <- file.path(out, paste0(name, "_annotated.rds"))
  if (!file.exists(f)) next
  obj <- readRDS(f)
  sc <- fread(file.path("results/tables", paste0(name, "_receptor_composite_scores.csv")))
  obj <- tryCatch(JoinLayers(obj, assay = "RNA"), error = function(e) obj)

  # 分组列优先级：age_group > bmi_class > condition > orig.ident
  g_col <- c("age_group", "bmi_class", "condition")[c("age_group", "bmi_class", "condition") %in%
             colnames(obj@meta.data)][1]
  if (is.na(g_col)) g_col <- "orig.ident"

  # A: UMAP by group
  pA <- DimPlot(obj, group.by = g_col, shuffle = TRUE) + ggtitle(paste0(name, ": ", g_col))
  # B: clusters
  pB <- DimPlot(obj, group.by = "seurat_clusters", label = TRUE) + ggtitle("clusters")
  # C: canonical markers
  mk <- if (name == "GSE176171_Hs") c("PDGFRA","ADIPOQ","PECAM1","MRC1","KIT") else c("PDGFRA","ADIPOQ","PECAM1","MRC1","KIT")
  pC <- FeaturePlot(obj, features = intersect(mk, rownames(obj)), ncol = 3)

  # D: cell composition stacked bar（细胞类型列优先级：原始注释 > SingleR）
  ct_col <- c("cell_type__custom", "SingleR_label")[c("cell_type__custom", "SingleR_label") %in%
              colnames(obj@meta.data)][1]
  comp <- as.data.table(obj@meta.data)
  comp <- comp[, .N, by = c(g_col, ct_col)]
  setnames(comp, c("group", "celltype", "N"))
  comp[, frac := N / sum(N), by = group]
  pD <- ggplot(comp, aes(x = group, y = frac, fill = celltype)) +
    geom_col() + theme_bw() + labs(title = "Cell composition")

  # G: composite ranking (top 15)
  pG <- ggplot(head(sc, 15), aes(x = reorder(gene, composite), y = composite)) +
    geom_col() + coord_flip() + theme_bw() +
    labs(title = "Neuronal receptor composite ranking", x = NULL)

  # H: top receptor heatmap across celltypes x group
  top_gene <- sc$gene[1]
  DefaultAssay(obj) <- "RNA"
  ct2 <- ifelse(is.na(ct_col), "all", obj@meta.data[[ct_col]])
  avg <- AverageExpression(obj, features = top_gene, assays = "RNA",
                           group.by = c(g_col))$RNA
  ht <- as.data.table(as.table(as.matrix(avg)))
  pH <- ggplot(ht, aes(x = V2, y = V1, fill = N)) + geom_tile() +
    scale_fill_viridis_c() + theme_bw() +
    labs(title = paste0(top_gene, " mean log1p expression"))

  pdf(file.path(fig, paste0(name, "_figure_panels.pdf")), width = 10, height = 8)
  for (p in list(pA, pB, pC, pD, pG, pH)) print(p)
  dev.off()
  message("wrote ", file.path(fig, paste0(name, "_figure_panels.pdf")))
}
