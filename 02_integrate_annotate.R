#!/usr/bin/env Rscript
# =============================================================================
# 02_integrate_annotate.R — 整合 + 注释（内存加固 + 增量重跑版）
# 骨膜篇原文流程：LogNormalize(scale=1e4) → vst HVG → CCA(FindIntegrationAnchors/
# IntegrateData) → 前 30 PC → UMAP(resolution=0.5) → SingleR + 标志基因注释。
# 脂肪版差异：人源数据集用 celldex::HumanPrimaryCellAtlasData 参考 +
# 文献标志基因（config$annotation）复核；骨膜篇为小鼠用 MouseRNAseqData。
#
# 2026-11-25 增量重跑加固（应对 GSE176067/GSE176171_Hs 的 IntegrateData 失败）：
#   1. 已有 <ds>_annotated.rds 的数据集自动跳过 —— 重跑只补未完成项；
#   2. anchors 落盘缓存 data/interim/cache/anchors_<ds>.rds —— 重跑省 35min–2h；
#   3. IntegrateData k.weight 自动降级重试 100→50→25 —— 解决
#      "Number of anchor cells is less than k.weight"（部分样本对 anchor 不足）；
#   4. 内存观测 [mem] 日志（Linux /proc 与 Windows PowerShell 双兼容）。
# 方法学不变：CCA 整合参数与骨膜篇一致，k.weight 降级只影响 anchor 加权
# 邻域大小，属同一框架内的数值稳定化处理。
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat); library(SingleR); library(celldex); library(yaml)
  library(ggplot2); library(patchwork)
})
set.seed(42)
cfg <- read_yaml("config/config.yaml")
out <- "data/interim"
cache_dir <- file.path(out, "cache"); dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
res <- "results/figures"; dir.create(res, showWarnings = FALSE, recursive = TRUE)

# ---- 文件日志：报错/消息同时写入 results/logs/02_integrate_annotate.log ----
# 控制台仍显示进度条（stdout split）；message/报错进日志文件（Windows 原生 GBK 编码，
# 阅读时用 GBK/UTF-8 均可识别）。排查时直接看这个文件，不依赖控制台缓冲。
logd <- "results/logs"; dir.create(logd, showWarnings = FALSE, recursive = TRUE)
log_con <- file(file.path(logd, "02_integrate_annotate.log"), open = "wt")
sink(log_con, type = "message")
sink(log_con, type = "output", split = TRUE)
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}, add = TRUE)

# ---- 内存观测（Linux /proc 与 Windows PowerShell 双兼容） -------------------
.ps_query <- function(cmd) {
  v <- tryCatch(system2("powershell",
                        c("-NoProfile", "-Command", cmd),
                        stdout = TRUE, stderr = FALSE),
                error = function(e) NA_character_)
  v <- v[!is.na(v) & nzchar(v)]
  suppressWarnings(as.numeric(v[1]))
}
mem_avail_mb <- function() {
  ml <- tryCatch(readLines("/proc/meminfo", warn = FALSE), error = function(e) character(0))
  ln <- grep("^MemAvailable:", ml, value = TRUE)
  if (length(ln) > 0) {
    v <- suppressWarnings(as.numeric(sub("kB$", "", trimws(sub("^[^:]*:", "", ln[1])))))
    if (!is.na(v)) return(v / 1024)
  }
  v <- .ps_query("(Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory")
  if (is.na(v)) NA_real_ else v / 1024
}
log_mem <- function(tag) {
  gc(verbose = FALSE)
  m <- mem_avail_mb()
  if (is.na(m)) message("[mem] ", format(Sys.time(), "%H:%M:%S"), " ", tag)
  else message("[mem] ", format(Sys.time(), "%H:%M:%S"), " ", sprintf("%-24s avail=%.0f MB", tag, m))
}
total_mem_gb <- function() {
  v <- suppressWarnings(tryCatch(as.numeric(readLines("/sys/fs/cgroup/memory.max", warn = FALSE)[1]),
                                 error = function(e) NA_real_))
  if (!is.na(v) && v < 1e15) return(v / 1073741824)
  ml <- tryCatch(readLines("/proc/meminfo", warn = FALSE), error = function(e) character(0))
  ln <- grep("^MemTotal:", ml, value = TRUE)
  if (length(ln) > 0) {
    v <- suppressWarnings(as.numeric(sub("kB$", "", trimws(sub("^[^:]*:", "", ln[1])))))
    if (!is.na(v)) return(v / 1048576)
  }
  v <- .ps_query("[math]::Round((Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory/1GB,1)")
  if (is.na(v)) NA_real_ else v
}

mem_gb <- total_mem_gb()
if (is.na(mem_gb)) {
  message("[mem] 无法读取内存总量；请确认可用内存 ≥ 12 GB 再跑 GSE176171_Hs")
} else {
  message(sprintf("[mem] 环境总内存: %.1f GB —— %s", mem_gb,
                  if (mem_gb < 12) "低于 12 GB，GSE176171_Hs 大概率 OOM" else "足够"))
}

# ---- IntegrateData：k.weight 降级重试 + 特征限制（内存修复 2026-11-26） -----
# 两类失败的经验：
#   A. GSE176067（30+ 样本）部分样本对 anchor 细胞 < 100 → 默认 k.weight=100 报错
#      "Number of anchor cells is less than k.weight" → 降级到 50/25 重试；
#   B. 默认 IntegrateData 对全部 ~30k 基因做校正，最后一步合并的密集矩阵
#      （3 万基因 × 全部细胞 × 8 B）单次分配 9.5 GB（GSE176067）/ 33 GB（Hs），
#      在 32 GB 机器上必然 'R_Calloc' could not allocate memory —— 这是
#      GSE176171_Hs 两次失败的真正原因（其报错被旧版 tryCatch 静默吞掉）。
#      修复：features.to.integrate 限定为前 integrate_features 个 HVG
#      （下游 UMAP/SingleR/标志基因评分只依赖 RNA assay，不受影响）。
# 方法学声明：整合表达矩阵限定于 top 2000 HVG + k.weight 50/25，
# 综述方法部分需各注一句。
if (is.null(cfg$integration$k_weight_ladder)) {
  kw_ladder <- c(50, 25)
} else {
  kw_ladder <- cfg$integration$k_weight_ladder
}
if (is.null(cfg$integration$integrate_features)) {
  n_integrate_features <- 2000L
} else {
  n_integrate_features <- as.integer(cfg$integration$integrate_features)
}
integrate_data_retry <- function(anchors, dims, features, ladder = kw_ladder) {
  for (kw in ladder) {
    res_i <- tryCatch(IntegrateData(anchorset = anchors, dims = dims, k.weight = kw,
                                    features.to.integrate = features),
                      error = function(e) e)
    if (!inherits(res_i, "error")) {
      message("  IntegrateData 成功 (k.weight=", kw, ", features=", length(features), ")")
      return(res_i)
    }
    if (grepl("k\\.weight", conditionMessage(res_i))) {
      message("  anchor 细胞不足以支撑 k.weight=", kw, "，降级重试 (",
              conditionMessage(res_i), ")")
    } else {
      stop(res_i)   # 内存等其他错误直接抛出，不吞
    }
  }
  stop("IntegrateData 在 k.weight 阶梯 ", paste(ladder, collapse = "/"), " 下均失败")
}

integrate_one <- function(obj, species = c("human", "mouse"), ds = "unknown") {
  species <- match.arg(species)
  log_mem("normalize+HVG 前")
  obj <- NormalizeData(obj, normalization.method = cfg$integration$normalize,
                       scale.factor = cfg$integration$scale_factor)
  obj <- FindVariableFeatures(obj, selection.method = cfg$integration$hvg_method)
  obj <- ScaleData(obj)
  log_mem("ScaleData(RNA) 后")

  # 按样本/batch 分组整合（若只有一个批次则跳过整合）。
  # 分组列优先级：biosample_id（GSE176171，供体级）> sample_id（其余数据集）
  # > orig.ident。GSE176171 若退回 orig.ident 会把 24 个供体当成一个批次、完全不整合。
  split_col <- if ("biosample_id" %in% colnames(obj@meta.data)) "biosample_id"
               else if ("sample_id" %in% colnames(obj@meta.data)) "sample_id"
               else "orig.ident"
  if (length(unique(obj@meta.data[[split_col]])) > 1) {
    obj[[split_col]] <- as.factor(obj@meta.data[[split_col]])
    # 记录用于 features.to.integrate 的 HVG 列表（必须在释放主对象之前取好）
    feats <- head(VariableFeatures(obj), n = n_integrate_features)
    af <- file.path(cache_dir, paste0("anchors_", ds, ".rds"))
    if (file.exists(af)) {
      message("  加载缓存 anchors: ", af)
      anchors <- readRDS(af)
    } else {
      anchors <- FindIntegrationAnchors(object.list = SplitObject(obj, split.by = split_col),
                                        dims = 1:cfg$integration$npcs)
      saveRDS(anchors, af)
      message("  anchors 已缓存: ", af)
    }
    log_mem("FindIntegrationAnchors 后")
    # IntegrateData 只从 anchorset 读取数据，主对象此时是重复的内存占用：
    # 释放 scale.data + 主对象本体，整合输出对象自带全部下游所需（已验证）。
    tryCatch(obj[["RNA"]]@layers[["scale.data"]] <- NULL, error = function(e) NULL)
    rm(obj); gc(verbose = FALSE)
    log_mem("IntegrateData 前（主对象已释放）")
    obj <- integrate_data_retry(anchors, 1:cfg$integration$npcs, features = feats)
    rm(anchors); gc(verbose = FALSE)
    # 输出对象若携带 RNA scale.data 也一并释放
    tryCatch(obj[["RNA"]]@layers[["scale.data"]] <- NULL, error = function(e) NULL)
    log_mem("IntegrateData 后")
  }
  DefaultAssay(obj) <- "integrated"
  obj <- ScaleData(obj)
  obj <- RunPCA(obj, verbose = FALSE)
  obj <- RunUMAP(obj, dims = 1:cfg$integration$umap_dims)
  obj <- FindNeighbors(obj, dims = 1:cfg$integration$umap_dims)
  obj <- FindClusters(obj, resolution = cfg$integration$cluster_resolution)
  log_mem("UMAP+cluster 后")
  obj
}

plot_and_save <- function(obj, name) {
  p1 <- DimPlot(obj, group.by = "seurat_clusters", label = TRUE) + ggtitle(paste(name, "clusters"))
  g <- grep("^(age_group|diet|BMI|bmi|condition)", colnames(obj@meta.data), value = TRUE)
  plots <- list(p1)
  if (length(g) > 0) plots[[2]] <- DimPlot(obj, group.by = g[1]) + ggtitle(g[1])
  pdf(file.path(res, paste0(name, "_umap.pdf")), width = 7 * length(plots), height = 6)
  print(wrap_plots(plots))
  dev.off()
}

for (ds in c("GSE176171_Hs", "GSE176171_Mm", "GSE235529", "GSE155960", "GSE176067")) {
  # 增量重跑：已完成的数据集直接跳过
  if (file.exists(file.path(out, paste0(ds, "_annotated.rds")))) {
    message("skip ", ds, " (已存在 annotated 对象)")
    next
  }
  f <- file.path(out, paste0(ds, "_qc.rds"))
  if (!file.exists(f)) { message("skip ", ds, " (no QC object)"); next }
  message("== integrate: ", ds)
  obj <- tryCatch(readRDS(f), error = function(e) { message("FAILED readRDS: ", conditionMessage(e)); NULL })
  if (is.null(obj)) next
  species <- if (ds == "GSE176171_Mm") "mouse" else "human"

  obj <- tryCatch(integrate_one(obj, species, ds),
                  error = function(e) { message("FAILED integrate: ", conditionMessage(e)); NULL })
  if (is.null(obj)) { rm(obj); gc(verbose = FALSE); next }

  # checkpoint：SingleR 之前先落盘，注释阶段崩了也不丢整合结果
  saveRDS(obj, file.path(out, paste0(ds, "_integrated.rds")))
  plot_and_save(obj, ds)
  log_mem("整合对象落盘后")

  # ---- 注释 -----------------------------------------------------------------
  obj <- tryCatch({
    # SingleR 直接吃 RNA 的 log-normalized 稀疏矩阵（20k 基因 × 13 万细胞），
    # 避免 as.SingleCellExperiment 把整个对象复制成 SCE 的巨大尖峰
    ref <- if (species == "human") HumanPrimaryCellAtlasData() else MouseRNAseqData()
    logcounts <- GetAssayData(obj, assay = "RNA", layer = "data")
    pred <- SingleR(test = logcounts, ref = ref, labels = ref$label.main,
                    method = "cluster", clusters = obj$seurat_clusters)
    rm(logcounts); gc(verbose = FALSE)
    obj$SingleR_label <- pred$pruned.labels[match(obj$seurat_clusters, rownames(pred))]
    log_mem("SingleR 后")

    # 文献标志基因复核（config$annotation$*_markers）
    markers <- if (species == "human") cfg$annotation$human_markers else cfg$annotation$mouse_markers
    marker_scores <- lapply(names(markers), function(ct) {
      feat <- intersect(markers[[ct]], rownames(obj))
      if (length(feat) == 0) {   # 标志基因与矩阵基因名零交集时 PercentageFeatureSet 会报错
        warning("no marker genes matched matrix for '", ct, "'; score set to 0")
        return(rep(0, ncol(obj)))
      }
      PercentageFeatureSet(obj, features = feat)
    })
    names(marker_scores) <- names(markers)
    for (ct in names(marker_scores)) obj[[paste0("score_", ct)]] <- marker_scores[[ct]]
    obj
  }, error = function(e) { message("FAILED annotate: ", conditionMessage(e)); obj })

  saveRDS(obj, file.path(out, paste0(ds, "_annotated.rds")))
  file.remove(file.path(out, paste0(ds, "_integrated.rds")))  # 清理 checkpoint
  message("== done: ", ds, " (cells=", ncol(obj), ", clusters=", length(unique(obj$seurat_clusters)), ")")
  rm(obj); gc(verbose = FALSE)
  log_mem(paste(ds, "收尾后"))
}
