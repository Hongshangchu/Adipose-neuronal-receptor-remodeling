#!/usr/bin/env Rscript
# =============================================================================
# 03_receptor_scoring.R — 神经元受体复合评分与排序（骨膜篇核心方法复刻）
# 复合分 = 0.30*ASPC/脂肪细胞均值表达 + 0.25*检出率 + 0.20*细胞类型特异性
#        + 0.15*最大均值表达 + 0.10*跨组 CV
# 仅 I 类（bona fide neuronal receptors）参与排序；II 类配体、III 类情境基因单列。
#
# 2026-11-28 审计修正（基于四个 annotated 对象实测元数据）：
#   - 老 02 流程的 GSE235529/GSE155960 无 SingleR_label 且 RNA 为逐样本多
#     layer → 本脚本自动补跑 SingleR（cluster 模式，结果写回 rds）并 JoinLayers
#   - Hs 有研究方原始注释 cell_type__custom（ASPC/adipocyte/mesothelium...，
#     HPA 的 SingleR 把脂肪细胞核错标成 Smooth_muscle），hub 定义优先用原始注释；
#     无原始注释时用 SingleR_label（SVF 中 Fibroblasts ≈ ASPC 区室，纳入 hub）
#   - hub_group 写回 annotated rds，供 04 的差异分析按枢纽细胞子集使用
# =============================================================================

# 注意：SingleR/celldex/org.*.eg.db 只经 requireNamespace 使用、绝不 attach——
# 它们会把 BiocGenerics/S4Vectors/GenomicRanges 挂上搜索路径，掩盖 t/unlist/lapply/
# sapply/split/table/rownames/intersect/rbind 等基础函数，导致 Seurat 的
# AverageExpression/FetchData 等内部逻辑报错（2026-11-28 已实测定案）
suppressPackageStartupMessages({
  library(Seurat)
  library(data.table); library(yaml); library(ggplot2)
})
set.seed(42)
cfg <- read_yaml("config/config.yaml")
out <- "data/interim"
res <- "results/tables"; dir.create(res, showWarnings = FALSE, recursive = TRUE)
w <- cfg$receptor_scoring$weights

load_geneset <- function(species) {
  f <- if (species == "human") cfg$receptor_scoring$genesets$human else cfg$receptor_scoring$genesets$mouse
  gs <- fread(f)
  list(receptors = gs$gene_symbol[gs$category == "receptor"],
       ligands   = gs$gene_symbol[gs$category == "ligand"],
       context   = gs$gene_symbol[gs$category == "context"])
}

# 归一化到 [0,1] 的 min-max 缩放（骨膜篇复合评分同款启发式）
mm <- function(x) (x - min(x)) / (max(x) - min(x) + 1e-12)

join_rna <- function(obj) tryCatch(JoinLayers(obj, assay = "RNA"),
                                   error = function(e) obj)

# Ensembl ID → 基因符号（GSE155960 的 RNA assay 用 ENSG 命名，SingleR 与
# 受体基因集都需要符号；org.*.eg.db 本机已装。映射后合并逐样本 layer。）
ensure_symbols <- function(obj, species) {
  rn <- rownames(obj[["RNA"]])
  if (!any(grepl("^ENS(G|MUSG|EURG)\\d+", rn))) return(obj)  # 已是符号命名
  message("  检测到 Ensembl ID（", sum(grepl("^ENS", rn)), "/", length(rn),
          "），用 org.*.eg.db 映射为基因符号")
  db <- if (species == "mouse") "org.Mm.eg.db" else "org.Hs.eg.db"
  if (!requireNamespace(db, quietly = TRUE)) stop("需要 ", db, " 包（Bioconductor）")
  orgdb <- getExportedValue(db, db)   # 不 attach，避免 BiocGenerics 掩盖基础函数
  sym <- AnnotationDbi::mapIds(orgdb, keys = rn, keytype = "ENSEMBL",
                                 column = "SYMBOL")
  keep <- !is.na(sym) & !duplicated(sym) & nzchar(sym)
  message("  映射成功: ", sum(keep), " / ", length(rn))
  rna <- subset(obj[["RNA"]], features = rn[keep])
  rownames(rna) <- sym[keep]
  obj[["RNA"]] <- rna
  rm(rna); gc(verbose = FALSE)
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj, assay = "RNA")   # 改名后必须合并，否则 GetAssayData 报错
  gc(verbose = FALSE)
  obj
}

# 补跑 SingleR（仅当对象缺 SingleR_label 时；结果写回对象）
# 若报错 "no common genes"（物种不匹配），自动换另一物种参考库重试
ensure_singler <- function(obj, species) {
  if ("SingleR_label" %in% colnames(obj@meta.data)) return(obj)
  message("  无 SingleR_label，补跑 SingleR（cluster 模式）")
  obj <- join_rna(obj)
  lc <- GetAssayData(obj, assay = "RNA", layer = "data")
  try_ref <- function(sp) {
    ref <- if (sp == "human") celldex::HumanPrimaryCellAtlasData()
           else celldex::MouseRNAseqData()
    SingleR::SingleR(test = lc, ref = ref, labels = ref$label.main,
                     clusters = obj$seurat_clusters)
  }
  pred <- tryCatch(try_ref(species),
                   error = function(e) {
                     if (grepl("no common genes", conditionMessage(e))) {
                       sp2 <- if (species == "human") "mouse" else "human"
                       message("  与 ", species, " 参考库无共同基因，改试 ", sp2)
                       try_ref(sp2)
                     } else stop(e)
                   })
  obj$SingleR_label <- pred$pruned.labels[match(obj$seurat_clusters, rownames(pred))]
  obj
}

# hub（ASPC/脂肪细胞区室）判定：优先研究方原始注释，其次 SingleR，最后全体
# pattern 可按数据集覆盖（snRNA 数据中 HPA 常把脂肪/血管壁核错标为 Smooth_muscle）
hub_vector <- function(obj, pattern = "ASPC|adipocyte|adipo|fibroblast|stem|preadipocyte") {
  if ("cell_type__custom" %in% colnames(obj@meta.data)) {
    message("  hub 判定：cell_type__custom (ASPC|adipocyte)")
    return(ifelse(grepl("ASPC|adipocyte|preadipocyte", obj$cell_type__custom,
                        ignore.case = TRUE), "hub", "other"))
  }
  if ("SingleR_label" %in% colnames(obj@meta.data)) {
    message("  hub 判定：SingleR_label (", pattern, ")")
    return(ifelse(grepl(pattern, as.character(obj$SingleR_label),
                        ignore.case = TRUE), "hub", "other"))
  }
  message("  hub 判定：无注释列，退回全体细胞")
  rep("all", ncol(obj))
}

score_dataset <- function(obj, species, hub_pat,
                          group_col = NULL) {
  gs <- load_geneset(species)
  rec <- unique(intersect(gs$receptors, rownames(obj)))
  if (length(rec) == 0) stop("no receptor genes matched")

  obj <- join_rna(obj)
  DefaultAssay(obj) <- "RNA"
  obj$hub_group <- hub_vector(obj, pattern = hub_pat)
  hub <- subset(obj, hub_group == "hub")
  if (ncol(hub) < 50) {
    warning("hub 细胞仅 ", ncol(hub), " 个，评分仍在全体细胞上进行")
    hub <- obj
  }

  # 无分组信息时造一个单值分组列，避免 group.by=NULL 走 Idents 路径——
  # v6 中 subset 后的对象 Idents 会丢失细胞名，AverageExpression 会报
  # "undefined columns selected"（2026-11-28 实测定案）
  if (is.null(group_col) || !group_col %in% colnames(obj@meta.data)) {
    hub$sc_group <- "all"
    group_col <- "sc_group"
  }

  avg  <- AverageExpression(hub, features = rec, assays = "RNA", layer = "data",
                            group.by = group_col)$RNA
  mean_expr <- rowMeans(as.matrix(avg))
  pct_expr  <- rowMeans(as.matrix(GetAssayData(hub, layer = "data")[rec, ] > 0))

  # 特异性：hub 均值 / (hub 均值 + 其他细胞均值)
  other <- subset(obj, hub_group == "other")
  if (ncol(other) > 50) {
    o_avg <- rowMeans(as.matrix(AverageExpression(other, features = rec,
                                                  assays = "RNA", layer = "data")$RNA))
    specificity <- mean_expr / (mean_expr + o_avg + 1e-12)
  } else {
    specificity <- rep(NA_real_, length(rec))
  }

  # 最大均值表达（按分组取最大）与跨组 CV；单分组时 max=mean、cv=0（自动成立）
  max_expr <- apply(as.matrix(avg), 1, max)
  cv_expr  <- apply(as.matrix(avg), 1, function(x) sd(x) / (mean(x) + 1e-12))

  score_dt <- data.table(
    gene = rec,
    mean_expr = mean_expr, pct_expr = pct_expr, specificity = specificity,
    max_expr = max_expr, cv_expr = cv_expr
  )
  cols <- c("mean_expr", "pct_expr", "specificity", "max_expr", "cv_expr")
  for (cn in cols) score_dt[[paste0(cn, "_n")]] <- mm(score_dt[[cn]])
  score_dt[is.na(specificity_n), specificity_n := 0]
  score_dt[, composite := w$mean_expr * mean_expr_n + w$pct_expr * pct_expr_n +
                          w$specificity * specificity_n + w$max_expr * max_expr_n +
                          w$cv * cv_expr_n]
  setorder(score_dt, -composite)
  list(dt = score_dt, obj = obj)
}

# hub 正则按数据集定制：
#   235529（人衰老轴，snRNA）：HPA 把脂肪/血管壁核错标 Smooth_muscle，
#     hub = 全部基质-血管区室（排除免疫/红系）
#   155960（小鼠肥胖轴）：同理用基质-血管区室
#   176067（人 SVF）：Fibroblasts≈ASPC + Tissue_stem_cells（不含内皮，SVF 内皮是真实血管）
#   Hs：研究方原始注释，正则仅作 fallback
DEFAULT_PAT <- "ASPC|adipocyte|adipo|fibroblast|stem|preadipocyte"
SVF_PAT     <- "ASPC|adipocyte|adipo|fibroblast|stem|preadipocyte"
STROMAL_PAT <- "fibroblast|stem|smooth_muscle|endothelial|pericyte|adipo"
jobs <- list(
  list(name = "GSE235529",    species = "human", group = "age_group",  hub_pat = STROMAL_PAT),
  list(name = "GSE155960",    species = "human", group = "condition",  hub_pat = STROMAL_PAT),
  list(name = "GSE176067",    species = "human", group = NULL,         hub_pat = SVF_PAT),
  list(name = "GSE176171_Hs", species = "human", group = "bmi_class",  hub_pat = DEFAULT_PAT),
  list(name = "GSE176171_Mm", species = "mouse", group = "diet_group", hub_pat = DEFAULT_PAT)
)

# 可选：环境变量 SCORE_ONLY="GSE176171_Hs[,其他名]" 只跑指定数据集
# （重生成单个对象后避免对其余三个重算重写；也避免大对象 saveRDS 重复落盘）
.only <- Sys.getenv("SCORE_ONLY")
if (nzchar(.only)) {
  .keep <- strsplit(.only, ",", fixed = TRUE)[[1]]
  jobs <- Filter(function(j) j$name %in% .keep, jobs)
  message("SCORE_ONLY: ", paste(vapply(jobs, `[[`, "", "name"), collapse = ", "))
}

for (j in jobs) {
  f <- file.path(out, paste0(j$name, "_annotated.rds"))
  if (!file.exists(f)) { message("skip ", j$name); next }
  message("== scoring: ", j$name)
  obj <- readRDS(f)
  if (!is.null(j$group) && !j$group %in% colnames(obj@meta.data)) {
    message("  分组列 ", j$group, " 不存在，改用 NULL；可用列：",
            paste(colnames(obj@meta.data), collapse = ", "))
    j$group <- NULL
  }
  obj <- ensure_symbols(obj, j$species)
  obj <- ensure_singler(obj, j$species)
  scored <- score_dataset(obj, j$species, hub_pat = j$hub_pat, group_col = j$group)
  dt <- scored$dt; obj <- scored$obj; rm(scored); gc(verbose = FALSE)
  fwrite(dt, file.path(res, paste0(j$name, "_receptor_composite_scores.csv")))
  print(head(dt[, .(gene, composite, mean_expr, pct_expr)], 15))

  top <- head(dt$gene, 10)
  pdf(file.path(res, "..", "figures", paste0(j$name, "_top_receptors.pdf")),
      width = 7, height = 5)
  print(VlnPlot(obj, features = top, group.by = j$group, pt.size = 0))
  dev.off()

  # 把 SingleR_label / hub_group 写回，供 04/06 使用
  # 原子写：先写 .tmp 再 rename——直接 saveRDS 若中途被杀会留下截断的 rds
  # （2026-11-28 已实际发生两次：GSE176171_Hs 对象被写成 274 MB 废文件）
  f_tmp <- paste0(f, ".tmp")
  saveRDS(obj, f_tmp)
  if (!file.rename(f_tmp, f)) {   # Windows 下 rename 覆盖已存在文件会失败，先删
    file.remove(f); file.rename(f_tmp, f)
  }
  rm(obj, dt); gc(verbose = FALSE)
}
