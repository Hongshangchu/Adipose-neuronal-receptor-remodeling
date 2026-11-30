#!/usr/bin/env Rscript
# =============================================================================
# 02_sketch_integrate.R — 大数据集的 Seurat v6 sketch 整合（通用版，已实测验证）
#
# 适用对象：全量 CCA IntegrateData 在 32 GB 机器上必败的数据集
#   - GSE176171_Hs：134,279 细胞 / 24 供体 → sketch 50k
#   - GSE176067：37,673 细胞 / 34 样本  → sketch ~25k（取细胞的 2/3）
#
# 流程（Seurat v6.0.0，2026-11-27 用合成数据端到端实测通过）：
#   1) 全量 normalize + HVG（稀疏，廉价）
#   2) SketchData(LeverageScore) → sketch assay 只含抽中的细胞
#   3) sketch 上 ScaleData(仅 2000 HVG 基因！) + PCA
#      —— 内存关键：默认 ScaleData 会稠密化全部 ~30k 基因（25k 细胞 × 30k × 8B ≈ 6 GB
#         加临时副本直接翻倍），是上次运行 commit 22.9 GB 触发系统交换的主因
#   4) SplitObject 后显式 subset 到各批次的 sketch 细胞，并丢弃 RNA assay
#      —— 关键坑（已实测）：v6 的 SplitObject 保留对象全部细胞，sketch assay 只填
#         抽中的细胞；不 subset 的话 IntegrateData 会在全部 37.7k 细胞上合并
#         34 个批次（非抽中细胞 sketch 数据为空），既慢又爆内存——上次 17h 无进展的根因
#   5) sketch 细胞上 CCA 整合（anchors 落盘缓存，重跑不再花 1-2 小时）
#   6) IntegrateData（k.weight 阶梯，features.to.integrate = 2000 HVG）
#   7) 把 integrated assay + PCA 挂回全量对象，ProjectData 投射出全细胞 pca.projected
#   8) 全量 UMAP/聚类（FindClusters 需显式 graph.name，v6 reduction 投射时图名会变）
#   9) SingleR 注释 + 文献标志基因复核
#
# 断点：cache/anchors_sketch_<ds>.rds、<ds>_integrated.rds（投射+UMAP+聚类后）、
#       <ds>_annotated.rds（最终）。任何一步中断，重跑自动从最近断点续。
#
# 方法学（综述需声明）：大数据集采用 sketch-based CCA 整合（抽 2/3 细胞），
#   features.to.integrate 限 2000 高变基因，k.weight 50/25 阶梯，投射回全量细胞；
#   sketch 细胞 <500 的微量批次不参与 anchor 整合（其细胞仍经投射进入整合空间，
#   原因：Seurat v6 IntegrateData 合并树对微量批次报确定性 LogMap 错误）。
#
# 用法：改下方 ds 变量后 source("scripts/R/02_sketch_integrate.R")
# 产出：data/interim/<ds>_annotated.rds + results/figures/<ds>_umap.pdf
# 日志：results/logs/02_sketch_integrate_<ds>.log（sink，关闭时才落盘）
#       results/logs/02_sketch_status_<ds>.txt（逐步即时落盘，可主机侧监控）
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat); library(SingleR); library(celldex); library(yaml)
  library(ggplot2); library(patchwork)
})
set.seed(42)
cfg <- read_yaml("config/config.yaml")
out <- "data/interim"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
res <- "results/figures"; dir.create(res, showWarnings = FALSE, recursive = TRUE)

# ---- Dataset selection ---------------------------------------------------------
# Default reproduces the primary human obesity analysis. For the optional
# GSE176067 workflow, set SKETCH_DATASET=GSE176067 before sourcing this file.
ds <- Sys.getenv("SKETCH_DATASET", unset = "GSE176171_Hs")
if (!ds %in% c("GSE176171_Hs", "GSE176067")) {
  stop("SKETCH_DATASET must be GSE176171_Hs or GSE176067; got: ", ds)
}
species <- "human"

# ---- 文件日志 + 逐步状态文件 ----------------------------------------------------
logd <- "results/logs"; dir.create(logd, showWarnings = FALSE, recursive = TRUE)
log_con <- file(file.path(logd, paste0("02_sketch_integrate_", ds, ".log")), open = "wt")
sink(log_con, type = "message")
sink(log_con, type = "output", split = TRUE)
on.exit({
  sink(type = "message"); sink(type = "output"); close(log_con)
}, add = TRUE)

status_f <- file.path(logd, paste0("02_sketch_status_", ds, ".txt"))
mark <- function(step_msg) {
  cat(format(Sys.time(), "%H:%M:%S"), " ", step_msg, "\n",
      file = status_f, append = TRUE)
}

# ---- 内存观测 ----------------------------------------------------------------
.ps_query <- function(cmd) {
  v <- tryCatch(system2("powershell", c("-NoProfile", "-Command", cmd),
                        stdout = TRUE, stderr = FALSE),
                error = function(e) NA_character_)
  v <- v[!is.na(v) & nzchar(v)]
  suppressWarnings(as.numeric(v[1]))
}
mem_avail_mb <- function() {
  v <- .ps_query("(Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory")
  if (is.na(v)) NA_real_ else v / 1024
}
log_mem <- function(tag) {
  gc(verbose = FALSE)
  m <- mem_avail_mb()
  if (is.na(m)) message("[mem] ", format(Sys.time(), "%H:%M:%S"), " ", tag)
  else message("[mem] ", format(Sys.time(), "%H:%M:%S"), " ",
               sprintf("%-28s avail=%.0f MB", tag, m))
  mark(paste0("[mem] ", tag))
}

f_qc      <- file.path(out, paste0(ds, "_qc.rds"))
f_final   <- file.path(out, paste0(ds, "_annotated.rds"))
f_check   <- file.path(out, paste0(ds, "_integrated.rds"))  # 投射+UMAP+聚类后的断点
f_anchor  <- file.path("data/interim/cache",
                       paste0("anchors_sketch_", ds, ".rds"))
dir.create("data/interim/cache", showWarnings = FALSE, recursive = TRUE)
stopifnot("找不到 QC 对象" = file.exists(f_qc))

if (file.exists(f_final)) {
  message(ds, " 已存在 annotated 对象，跳过")
  mark("skip: annotated exists")
} else {
  # ==========================================================================
  # 阶段一：整合 + 投射 + UMAP/聚类（断点：f_check）
  # ==========================================================================
  if (file.exists(f_check)) {
    obj <- readRDS(f_check)
    message("从断点续跑：加载 ", f_check, " (", ncol(obj), " cells)")
    mark("resume from integrated checkpoint")
  } else {
    obj <- readRDS(f_qc)
    split_col <- if ("biosample_id" %in% colnames(obj@meta.data)) "biosample_id" else "sample_id"
    n_batches <- length(unique(obj@meta.data[[split_col]]))
    message("== sketch integrate: ", ds, " (", ncol(obj), " cells, ",
            n_batches, " batches, split by ", split_col, ")")
    mark(paste0("start: ", ncol(obj), " cells, ", n_batches, " batches"))
    log_mem("载入后")

    # ---- 1) 全量 normalize + HVG（稀疏，廉价） ------------------------------
    obj <- NormalizeData(obj, normalization.method = cfg$integration$normalize,
                         scale.factor = cfg$integration$scale_factor)
    obj <- FindVariableFeatures(obj, selection.method = cfg$integration$hvg_method)
    feats <- head(VariableFeatures(obj),
                  n = if (is.null(cfg$integration$integrate_features)) 2000L
                      else as.integer(cfg$integration$integrate_features))
    log_mem("normalize+HVG 后")

    # ---- 2) Sketch ------------------------------------------------------------
    n_sketch <- min(if (is.null(cfg$integration$sketch_ncells)) 50000L
                    else as.integer(cfg$integration$sketch_ncells),
                    floor(ncol(obj) * 2 / 3))
    message("  sketch 细胞数: ", n_sketch, " / ", ncol(obj))
    obj <- SketchData(object = obj, ncells = n_sketch, method = "LeverageScore",
                      sketched.assay = "sketch")
    DefaultAssay(obj) <- "sketch"
    log_mem("SketchData 后")
    mark("SketchData done")

    # ---- 3) sketch ScaleData（仅 HVG！）+ PCA --------------------------------
    obj <- ScaleData(obj, features = feats)
    VariableFeatures(obj) <- feats
    obj <- RunPCA(obj, npcs = cfg$integration$npcs, verbose = FALSE)
    log_mem("sketch ScaleData+PCA 后")
    mark("sketch PCA done")

    # ---- 4) 拆批 → 显式 subset 到 sketch 细胞 → 丢 RNA（内存/正确性关键） ----
    obj[[split_col]] <- as.factor(obj@meta.data[[split_col]])
    obj.list <- SplitObject(obj, split.by = split_col)
    obj.list <- lapply(obj.list, function(x) {
      DefaultAssay(x) <- "sketch"
      x <- subset(x, cells = colnames(x[["sketch"]]))
      x[["RNA"]] <- NULL
      x
    })
    rm(obj); gc(verbose = FALSE)   # 全量对象暂释放，anchors 阶段只占 sketch 内存
    log_mem("split+subset 后")

    # ---- 4b) 剔除 sketch 细胞过少的批次（2026-11-28 实测定案） ----------------
    # GSE176171_Hs 中 sketch 细胞 <500 的 4 个批次（132–388 细胞）会使
    # Seurat v6 IntegrateData 的合并树在固定节点报
    # "invalid class LogMap object: Rownames must be supplied"——数据驱动的
    # 确定性 bug，与 k.weight 无关（5/25/50 全灭，同一合并节点）。
    # 剔除后这些批次的细胞不丢失：ProjectData 会把全量细胞（含剔除批次）
    # 投射回整合空间。可用 MIN_SKETCH_CELLS 环境变量调整阈值。
    min_sk <- if (nzchar(Sys.getenv("MIN_SKETCH_CELLS"))) {
      as.integer(Sys.getenv("MIN_SKETCH_CELLS"))
    } else {
      500L
    }
    nc_sk <- vapply(obj.list, function(x) as.numeric(ncol(x)), 1)
    drop_nm <- names(obj.list)[nc_sk < min_sk]
    if (length(drop_nm) > 0L) {
      message("  剔除 sketch 细胞 < ", min_sk, " 的批次 ", length(drop_nm),
              " 个（细胞保留，经投射回整合空间）: ", paste(drop_nm, collapse = ", "))
      obj.list <- obj.list[nc_sk >= min_sk]
    }
    mark(paste0("split+subset done; dropped tiny batches: ",
                paste(drop_nm, collapse = ",")))
    mark("split+subset done")

    # ---- 5) sketch CCA anchors（磁盘缓存；RECOMPUTE_ANCHORS=1 强制重算） -------
    if (file.exists(f_anchor) && Sys.getenv("RECOMPUTE_ANCHORS") != "1") {
      sketch_anchors <- readRDS(f_anchor)
      message("  加载缓存 anchors: ", f_anchor)
      mark("anchors loaded from cache")
    } else {
      if (file.exists(f_anchor)) message("  RECOMPUTE_ANCHORS=1，忽略缓存重算 anchors")
      sketch_anchors <- FindIntegrationAnchors(
        object.list = obj.list,
        dims = 1:cfg$integration$npcs)
      saveRDS(sketch_anchors, f_anchor)
      message("  anchors 已缓存: ", f_anchor)
      mark("anchors computed+cached")
    }
    rm(obj.list); gc(verbose = FALSE)
    log_mem("sketch FindIntegrationAnchors 后")

    # ---- 6) sketch IntegrateData（k.weight 阶梯） ------------------------------
    kw_ladder <- if (is.null(cfg$integration$k_weight_ladder)) c(50, 25)
                 else cfg$integration$k_weight_ladder
    idone <- FALSE
    for (kw in kw_ladder) {
      res_i <- tryCatch(IntegrateData(anchorset = sketch_anchors,
                                      dims = 1:cfg$integration$npcs, k.weight = kw,
                                      features.to.integrate = feats),
                        error = function(e) e)
      if (!inherits(res_i, "error")) {
        message("  sketch IntegrateData 成功 (k.weight=", kw, ")")
        idone <- TRUE
        break
      }
      if (grepl("k\\.weight|LogMap|Rownames", conditionMessage(res_i))) {
        message("  anchor 权重问题（k.weight/LogMap），k.weight=", kw, " 降级重试")
      } else stop(res_i)
    }
    if (!idone) stop("sketch IntegrateData 在阶梯 ", paste(kw_ladder, collapse = "/"), " 下均失败")
    rm(sketch_anchors); gc(verbose = FALSE)
    log_mem("sketch IntegrateData 后")
    mark("IntegrateData done")

    # ---- 7) integrated PCA → 挂回全量对象 → ProjectData 投射 ------------------
    DefaultAssay(res_i) <- "integrated"
    res_i <- ScaleData(res_i, features = feats)
    res_i <- RunPCA(res_i, npcs = cfg$integration$npcs, verbose = FALSE)
    log_mem("sketch integrated PCA 后")

    obj <- readRDS(f_qc)           # 重新载入全量对象（QC 状态，无 data 层，省内存）
    obj <- NormalizeData(obj, normalization.method = cfg$integration$normalize,
                         scale.factor = cfg$integration$scale_factor)
    obj[["integrated"]] <- res_i[["integrated"]]
    obj[["pca.int"]] <- res_i[["pca"]]
    rm(res_i); gc(verbose = FALSE)
    log_mem("integrated 挂回全量后")

    obj <- ProjectData(object = obj, assay = "RNA",
                       sketched.assay = "integrated",
                       sketched.reduction = "pca.int",
                       full.reduction = "pca.projected",
                       dims = 1:cfg$integration$npcs)
    log_mem("ProjectData 后")
    mark("ProjectData done")
    obj[["sketch"]] <- NULL        # 投射完成后 sketch assay 不再需要，释放内存
    gc(verbose = FALSE)

    # ---- 8) 全量 UMAP + 聚类 ---------------------------------------------------
    message("  全量降维使用 reduction: pca.projected")
    obj <- RunUMAP(obj, dims = 1:cfg$integration$umap_dims,
                   reduction = "pca.projected")
    obj <- FindNeighbors(obj, dims = 1:cfg$integration$umap_dims,
                         reduction = "pca.projected")
    gname <- grep("_snn$", Graphs(obj), value = TRUE)[1]
    message("  聚类使用 graph: ", gname)
    obj <- FindClusters(obj, resolution = cfg$integration$cluster_resolution,
                        graph.name = gname)
    log_mem("全量 UMAP+cluster 后")
    mark("UMAP+clusters done")

    saveRDS(obj, f_check)
    mark("checkpoint saved: integrated")
  }

  # ---- 9) UMAP 图 ---------------------------------------------------------------
  p1 <- DimPlot(obj, group.by = "seurat_clusters", label = TRUE) + ggtitle("clusters")
  g <- grep("^(age_group|diet|BMI|bmi|condition)", colnames(obj@meta.data), value = TRUE)
  plots <- list(p1)
  if (length(g) > 0) plots[[2]] <- DimPlot(obj, group.by = g[1]) + ggtitle(g[1])
  pdf(file.path(res, paste0(ds, "_umap.pdf")), width = 7 * length(plots), height = 6)
  print(wrap_plots(plots))
  dev.off()
  mark("umap pdf done")

  # ---- 10) SingleR ---------------------------------------------------------------
  # QC 对象的 RNA assay 带逐批次 layers（v5 特性），GetAssayData 前必须合并，
  # 否则报错 "GetAssayData doesn't work for multiple layers in v5 assay"
  # 不探测 layer 状态，直接尝试合并；已合并时 JoinLayers 会报错，捕获后跳过
  obj <- tryCatch(JoinLayers(obj, assay = "RNA"),
                  error = function(e) {
                    message("  JoinLayers 跳过（可能已合并）: ", conditionMessage(e))
                    obj
                  })
  log_mem("JoinLayers 后")
  mark("JoinLayers done")
  ref <- if (species == "human") HumanPrimaryCellAtlasData() else MouseRNAseqData()
  logcounts <- GetAssayData(obj, assay = "RNA", layer = "data")
  pred <- SingleR(test = logcounts, ref = ref, labels = ref$label.main,
                  method = "cluster", clusters = obj$seurat_clusters)
  rm(logcounts); gc(verbose = FALSE)
  obj$SingleR_label <- pred$pruned.labels[match(obj$seurat_clusters, rownames(pred))]
  log_mem("SingleR 后")
  mark("SingleR done")

  # ---- 11) 文献标志基因复核 ------------------------------------------------------
  markers <- if (species == "human") cfg$annotation$human_markers else cfg$annotation$mouse_markers
  for (ct in names(markers)) {
    feat <- intersect(markers[[ct]], rownames(obj))
    if (length(feat) == 0) {
      warning("no marker genes matched matrix for '", ct, "'; score set to 0")
      obj[[paste0("score_", ct)]] <- 0
    } else {
      obj[[paste0("score_", ct)]] <- PercentageFeatureSet(obj, features = feat)
    }
  }
  mark("marker scores done")

  saveRDS(obj, f_final)
  file.remove(f_check)
  message("== done: ", ds, " (cells=", ncol(obj),
          ", clusters=", length(unique(obj$seurat_clusters)), ")")
  mark(paste0("DONE: cells=", ncol(obj),
              " clusters=", length(unique(obj$seurat_clusters))))
  log_mem("收尾后")
}
