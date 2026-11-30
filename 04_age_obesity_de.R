#!/usr/bin/env Rscript
# =============================================================================
# 04_age_obesity_de.R — 分组差异表达（R 端预跑；正式 DE 在 Scanpy 端
# 以 Wilcoxon + BH-FDR 复刻骨膜篇，见 scripts/python/09_scanpy_de.py）
#
# 重要声明（与骨膜篇 Limitations 一致）：同一样本来源的细胞核不是独立生物学
# 重复，所有分组比较报告为描述性趋势；细胞级 DE 为探索性分析。
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(yaml)
})
set.seed(42)
cfg <- read_yaml("config/config.yaml")
out <- "data/interim"
res <- "results/tables"; dir.create(res, showWarnings = FALSE, recursive = TRUE)

run_de <- function(name, group_col, ident_1, ident_2, hub_only = TRUE) {
  f <- file.path(out, paste0(name, "_annotated.rds"))
  if (!file.exists(f)) { message("skip ", name); return(invisible(NULL)) }
  obj <- readRDS(f)
  if (!group_col %in% colnames(obj@meta.data)) {
    message(name, ": group column '", group_col, "' not found; available: ",
            paste(colnames(obj@meta.data), collapse = ", "))
    return(invisible(NULL))
  }
  # 老对象 RNA 为逐样本多 layer，FindMarkers/GetAssayData 前必须合并
  obj <- tryCatch(JoinLayers(obj, assay = "RNA"), error = function(e) obj)
  if (hub_only) {
    if (!"hub_group" %in% colnames(obj@meta.data)) {
      # 03 未跑过则按同一规则现场判定 hub（ASPC/脂肪细胞区室）
      if ("cell_type__custom" %in% colnames(obj@meta.data)) {
        obj$hub_group <- ifelse(grepl("ASPC|adipocyte|preadipocyte",
                                      obj$cell_type__custom, ignore.case = TRUE),
                                "hub", "other")
      } else if ("SingleR_label" %in% colnames(obj@meta.data)) {
        obj$hub_group <- ifelse(grepl("ASPC|adipocyte|adipo|fibroblast|stem|preadipocyte",
                                      as.character(obj$SingleR_label), ignore.case = TRUE),
                                "hub", "other")
      }
    }
    if ("hub_group" %in% colnames(obj@meta.data)) {
      obj <- subset(obj, cells = colnames(obj)[obj$hub_group == "hub"])
    }
    message("  hub 子集细胞数: ", ncol(obj))
  }
  Idents(obj) <- obj@meta.data[[group_col]]
  de <- FindMarkers(obj, ident.1 = ident_1, ident.2 = ident_2,
                    logfc.threshold = 0.1, min.pct = cfg$de$min_pct,
                    test.use = "wilcox")
  de$gene <- rownames(de)
  de$comparison <- paste(ident_1, "vs", ident_2)
  de$dataset <- name
  fwrite(as.data.table(de), file.path(res, paste0(name, "_DE_",
             gsub("[^A-Za-z0-9]", "", paste(ident_1, ident_2)), ".csv")))
  invisible(de)
}

# 衰老主轴（人）：Old vs Young
run_de("GSE235529", "age_group", "Old", "Young")
# 肥胖主轴（人）：obese vs lean（bmi_class 由 01_load_qc.R 按 bmi<25/25-30/>=30 派生）
run_de("GSE176171_Hs", "bmi_class", "obese", "lean")
# 肥胖轴（鼠）：HFD vs chow（diet_group 由 01_load_qc.R 从 diet__type 派生）
run_de("GSE176171_Mm", "diet_group", "HFD", "Chow")
run_de("GSE155960", "condition", "Obese", "Lean")

cat("DE tables written to results/tables/. NOTE: descriptive, exploratory cell-level DE.\n")
