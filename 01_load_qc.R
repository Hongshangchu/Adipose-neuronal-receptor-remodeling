#!/usr/bin/env Rscript
# =============================================================================
# 01_load_qc.R — 数据读入 + 质控
# scRNA-seq: 500–3000 genes, <=10% mitochondrial reads, >=500 counts.
# snRNA-seq: 500–12000 genes, <=30% mitochondrial reads, >=500 counts.
# 阈值依据 config/config.yaml 和 docs/ANALYSIS_PLAN.md；DoubletFinder 按样本检测。
#
# 数据格式（已按下载文件实际结构核对，2026-11-23）：
#   GSE235529  RAW.tar: GSM*_BA##_processed.csv.gz  基因 x 细胞（GeneID=ENSG_SYMBOL）
#   GSE155960  RAW.tar: GSM*_CD45[N|P]-[L|O]#.csv.gz 基因 x 细胞（ENSG，无符号）
#   GSE176067  RAW.tar: GSM*_Hs_SAT_SVF_*.dge.tsv.gz 基因 x 细胞
#   GSE176171  10X mtx + cell_metadata.tsv.gz（键列 cell_id，58 列已核对）
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table)
  library(DoubletFinder); library(yaml); library(future)
})
plan("sequential")
set.seed(42)

cfg  <- read_yaml("config/config.yaml")
# 配置路径硬校验（2026-11-23 教训：cfg$doubletfinder$pN 误写漏了 qc 层级，
# NULL 参与算术静默变成 numeric(0)，拖到 doubletFinder 内部才炸出
# sample.int 'size' 无效，单次排查代价 40 分钟 paramSweep）。
# 全键校验：NULL 参与比较/算术会静默产生 logical(0)/numeric(0)，拖到运行中段才炸
# （2026-11-23 两次教训：pN 漏层级、容器内 config 未同步导致 max_mt_pct_snRNA 缺失）。
# 任何一个键缺失都在这里立刻报出键名。
required_cfg <- list(
  "qc.min_genes"              = cfg$qc$min_genes,
  "qc.max_genes"              = cfg$qc$max_genes,
  "qc.max_mt_pct"             = cfg$qc$max_mt_pct,
  "qc.min_total_counts"       = cfg$qc$min_total_counts,
  "qc.max_genes_snRNA"        = cfg$qc$max_genes_snRNA,
  "qc.max_mt_pct_snRNA"       = cfg$qc$max_mt_pct_snRNA,
  "qc.doubletfinder.pN"       = cfg$qc$doubletfinder$pN,
  "qc.doubletfinder.min_rate" = cfg$qc$doubletfinder$min_rate,
  "qc.doubletfinder.workers"  = cfg$qc$doubletfinder$workers,
  "integration.npcs"          = cfg$integration$npcs
)
# 字符串型配置单独校验（hvg_method 是字符串，不参与上面的 numeric 检查）
if (!is.character(cfg$integration$hvg_method) || length(cfg$integration$hvg_method) != 1) {
  stop("config: integration.hvg_method must be a single string, got: ",
       paste(capture.output(str(cfg$integration$hvg_method)), collapse = " "))
}
bad <- names(required_cfg)[!vapply(required_cfg, is.numeric, logical(1))]
if (length(bad) > 0) {
  stop("config/config.yaml is missing or has non-numeric keys: ", paste(bad, collapse = ", "),
       "\nYour config file is likely OUTDATED — re-sync it from the repository ",
       "(it must contain qc.max_mt_pct_snRNA: 30 and qc.max_genes_snRNA: 12000).")
}
raw  <- "data/raw"
out  <- "data/interim"; dir.create(out, showWarnings = FALSE, recursive = TRUE)

# 保留的元数据列（GSE176171 cell_metadata 实际列名，已核对原始文件）
KEEP_META <- c("biosample_id", "depot__ontology_label", "fat__type",
               "sex__ontology_label", "organism_age", "organism_age__group",
               "bmi", "bmi__group", "diet__type",
               "cell_type__custom", "cell_subtype__custom")

# ---------------------------------------------------------------------------
# 工具函数
# ---------------------------------------------------------------------------

# 复合 GeneID（ENSG00000223972_DDX11L1）→ 基因符号；纯 ENSG 原样返回
strip_ensg <- function(x) {
  out <- sub("^ENSG[0-9]+_", "", x)
  out <- sub("^ENSMUSG[0-9]+_", "", out)
  make.unique(out)
}

# ENSG → symbol 映射表（用 GSE176171 features.tsv.gz，覆盖 GSE155960 无符号问题）
ensg_map <- function() {
  f <- file.path(raw, "GSE176171", "GSE176171_Hs10X.counts.features.tsv.gz")
  if (!file.exists(f)) return(NULL)
  ft <- fread(f, header = FALSE)
  setNames(as.character(ft[[2]]), as.character(ft[[1]]))
}

# ---------------------------------------------------------------------------
# 数据集读入函数
# ---------------------------------------------------------------------------

#' GSE176171（Emont）：GEO 文件名带前缀的 10X 格式人/鼠矩阵 + 逐细胞 metadata
load_GSE176171 <- function(species = c("Hs", "Mm")) {
  species <- match.arg(species)
  d <- file.path(raw, "GSE176171")
  pre <- paste0("GSE176171_", species, "10X.counts.")
  counts <- Matrix::readMM(gzfile(file.path(d, paste0(pre, "mtx.gz"))))
  features <- data.table::fread(file.path(d, paste0(pre, "features.tsv.gz")), header = FALSE)
  barcodes <- data.table::fread(file.path(d, paste0(pre, "barcodes.tsv.gz")), header = FALSE)
  rownames(counts) <- make.unique(as.character(features[[2]]))   # gene symbol 列
  colnames(counts) <- as.character(barcodes[[1]])

  meta <- fread(file.path(d, "GSE176171_cell_metadata.tsv.gz"))
  # 关键修复（2026-11-23 实测）：合并矩阵的 barcode 在多样本间重名，导致
  # DoubletFinder paramSweep/find.pK 崩溃（xtfrm.data.frame 错误）。
  # cell_metadata 与矩阵逐行同序，且 cell_id = biosample_barcode 唯一，
  # 直接用它做细胞名，同时解决重名与元数据对齐。
  if (nrow(meta) == ncol(counts)) {
    colnames(counts) <- meta$cell_id
    m <- seq_len(ncol(counts))
    message("  cell naming: metadata order == matrix column order; using cell_id")
  } else {
    meta$key <- meta$cell_id
    m <- match(colnames(counts), meta$key)
    if (mean(!is.na(m)) < 0.5) {
      # 回退：按 10X barcode（cell_id 最后 16 字符）匹配
      meta$key <- substr(meta$cell_id, nchar(meta$cell_id) - 15, nchar(meta$cell_id))
      m <- match(colnames(counts), meta$key)
    }
  }
  keep <- !is.na(m)
  counts <- counts[, keep]
  obj <- CreateSeuratObject(counts = counts, project = paste0("GSE176171_", species),
                            min.cells = 3, min.features = 0)
  for (cn in KEEP_META) {
    if (cn %in% colnames(meta)) obj[[cn]] <- meta[[cn]][m[keep]]
  }
  # 派生分组：BMI 三层 + 肥胖轴二分（Emont 人源队列按 BMI 分层）
  if (!is.null(obj$bmi)) {
    obj$bmi_class <- cut(as.numeric(obj$bmi), breaks = c(0, 25, 30, Inf),
                         labels = c("lean", "overweight", "obese"), right = FALSE)
  }
  # 鼠：饮食分组
  if (!is.null(obj$diet__type)) {
    obj$diet_group <- ifelse(grepl("high", tolower(as.character(obj$diet__type))), "HFD", "Chow")
  }
  obj
}

#' 通用：RAW.tar 解压后为 per-sample 基因 x 细胞 CSV/TSV 矩阵（gzip）
#' pattern: 计数文件匹配模式；label_fn: 从文件名提取分组标签的函数
load_matrix_tar <- function(gse, project, pattern, label_fn = NULL, sep = "auto") {
  d <- file.path(raw, gse)
  tar <- file.path(d, paste0(gse, "_RAW.tar"))
  exdir <- file.path(d, "extracted")
  if (!dir.exists(exdir)) untar(tar, exdir = exdir)
  files <- list.files(exdir, pattern = pattern, full.names = TRUE,
                      recursive = TRUE, ignore.case = TRUE)
  if (length(files) == 0) stop("no files matching ", pattern, " in ", gse)
  message("  ", gse, ": ", length(files), " sample files")
  objs <- lapply(files, function(f) {
    sid <- gsub("\\.(csv|tsv|txt)(\\.gz)?$", "", basename(f), ignore.case = TRUE)
    dt <- fread(f, sep = sep)
    genes <- dt[[1]]
    mat <- as.matrix(dt[, -1])
    rownames(mat) <- strip_ensg(as.character(genes))
    # 纯 ENSG（GSE155960）→ 用 features 表映射符号
    if (any(grepl("^ENSG", rownames(mat)))) {
      mp <- ensg_map()
      if (!is.null(mp)) {
        newnames <- ifelse(rownames(mat) %in% names(mp), mp[rownames(mat)], rownames(mat))
        rownames(mat) <- make.unique(newnames)
      }
    }
    obj <- CreateSeuratObject(counts = as(mat, "sparseMatrix"),
                              project = paste0(project, "_", sid),
                              min.cells = 3, min.features = 0)
    obj$sample_id <- sid
    if (!is.null(label_fn)) {
      lab <- label_fn(sid)
      for (nm in names(lab)) obj[[nm]] <- lab[[nm]]
    }
    obj
  })
  if (length(objs) > 1) {
    merge(objs[[1]], y = objs[-1], project = project)
  } else {
    objs[[1]]
  }
}

#' GSE235529（Sparks/Whytock，iCELL8 全长 snRNA）：GSM*_BA##_processed.csv.gz
#' 分组标签取自 GEO 官方 GSE235529_README.txt（2026-11-23 下载核对；
#' 样本文件名中不含 Old/Young 字样，旧版按文件名 grep 会把全部样本误标为 Young）。
# 官方映射（README 原文）：Older_F: BA01,07,09,17,22 | Older_M: BA14,24,26,27,31
#                          Younger_F: BA08,10,15,18,20 | Younger_M: BA06,16,19,23,30
GSE235529_DONOR <- c(
  BA01 = "Older_Female",  BA06 = "Younger_Male",   BA07 = "Older_Female",
  BA08 = "Younger_Female", BA09 = "Older_Female",  BA10 = "Younger_Female",
  BA14 = "Older_Male",    BA15 = "Younger_Female", BA16 = "Younger_Male",
  BA17 = "Older_Female",  BA18 = "Younger_Female", BA19 = "Younger_Male",
  BA20 = "Younger_Female", BA22 = "Older_Female",  BA23 = "Younger_Male",
  BA24 = "Older_Male",     BA26 = "Older_Male",     BA27 = "Older_Male",
  BA30 = "Younger_Male",   BA31 = "Older_Male")

load_GSE235529 <- function() {
  obj <- load_matrix_tar(
    "GSE235529", "GSE235529",
    pattern = "_processed\\.csv\\.gz$",
    label_fn = function(sid) {
      ba <- sub("^.*_(BA[0-9]+)_.*$", "\\1", sid)
      lab <- unname(GSE235529_DONOR[ba])
      if (is.na(lab)) stop("no donor mapping for ", sid)
      list(
        age_group = ifelse(grepl("^Older", lab), "Old", "Young"),
        sex       = ifelse(grepl("Female$", lab), "F", "M")
      )
    })
  obj
}

#' GSE155960（Hildreth）：GSM*_CD45[N|P]-[L|O]#.csv.gz（L=lean, O=obese）
load_GSE155960 <- function() {
  load_matrix_tar(
    "GSE155960", "GSE155960",
    pattern = "\\.csv\\.gz$",
    label_fn = function(sid) list(
      condition = ifelse(grepl("-O[0-9]", sid), "Obese", "Lean"),
      fraction  = ifelse(grepl("CD45P", sid), "CD45_pos", "CD45_neg")
    ))
}

#' GSE176067（Emont SVF Drop-seq）：*.dge.tsv.gz
load_GSE176067 <- function() {
  load_matrix_tar("GSE176067", "GSE176067", pattern = "\\.dge\\.tsv\\.gz$")
}

# ---------------------------------------------------------------------------
# 双联体检测（2026-11-23 重构）
# ---------------------------------------------------------------------------
# 设计决策：弃用 doubletFinder() 函数本身，改用"逐样本 paramSweep + 直接从
# sweep 结果分类"。理由：
#   1) 生物学上双联体只会在同一捕获通道（同一 biosample/芯片）内形成，逐样本
#      检测才是正确单元（DoubletFinder issue #225 的官方建议用法）；
#   2) doubletFinder() 在 R 4.4 下有多个上游 bug（issue #228/#238），且它对
#      全量细胞建 (n_real+n_doublets)^2 的完整距离矩阵——137k 细胞需 ~270 GB
#      内存，必然 OOM；paramSweep 内部把每轮限制在 1 万细胞，内存安全；
#   3) paramSweep 返回的 sweep.list 里本来就存有每个 pN-pK 组合的 pANN 向量
#      （对 <=1 万的样本即全部细胞），按 nExp 取 pANN 最高的细胞即为 Doublet，
#      这与 doubletFinder() 的分类逻辑完全等价，但代码在我们自己手里。
# 每个样本的 paramSweep 结果缓存到 data/interim/cache/，重跑可断点续算。

# summarizeSweep(GT=FALSE) 输出 pN/pK/BCreal；按 pK 聚合取 BCmetric 最大者。
# 等价于 find.pK() 官方逻辑（MeanBC=mean(BCreal)，VarBC=sd(BCreal)^2，
# BCmetric=MeanBC/VarBC），但避开其在 R 4.4 + Seurat 5 下的 xtfrm bug。
pick_pK <- function(sweep) {
  if (!all(c("pK", "BCreal") %in% colnames(sweep))) {
    stop("summarizeSweep output lacks pK/BCreal columns: ", paste(colnames(sweep), collapse = ", "))
  }
  ss <- data.frame(
    pK = suppressWarnings(as.numeric(as.character(sweep$pK))),
    BCreal = suppressWarnings(as.numeric(as.character(sweep$BCreal)))
  )
  ss <- ss[!is.na(ss$pK) & !is.na(ss$BCreal), , drop = FALSE]
  agg <- do.call(rbind, lapply(sort(unique(ss$pK)), function(pk) {
    v <- ss$BCreal[ss$pK == pk]
    data.frame(pK = pk, MeanBC = mean(v), VarBC = stats::sd(v)^2)
  }))
  agg$BCmetric <- agg$MeanBC / pmax(agg$VarBC, 1e-12)
  agg$pK[which.max(agg$BCmetric)]
}

# 从 sweep.list 中按数值匹配取出 (pN, pK) 对应的 pANN 命名向量
# 细胞名取元素的 rownames（paramSweep 存的就是 real.cells）；个别构建若连
# rownames 都没存，则退化为假定 sweep 顺序与对象细胞顺序一致（仅当长度吻合）。
get_pANN <- function(sweep.list, pN, pK, cells = NULL) {
  nm <- names(sweep.list)
  parts <- do.call(rbind, strsplit(sub("^pN_", "", nm), "_pK_"))
  pn <- as.numeric(parts[, 1])
  pk <- suppressWarnings(as.numeric(parts[, 2]))
  i <- which(abs(pn - pN) < 1e-9 & abs(pk - pK) < 1e-9)
  if (length(i) != 1) {
    stop("cannot find unique pANN for pN=", pN, " pK=", pK,
         " (matches: ", length(i), ")")
  }
  el <- sweep.list[[i]]
  pANN <- el$pANN
  rn <- rownames(el)
  if (is.null(rn)) rn <- names(pANN)
  if (is.null(rn)) {
    if (!is.null(cells) && length(pANN) == length(cells)) {
      message("    pANN element has no rownames; assuming sweep order == object cell order")
      rn <- cells
    } else {
      stop("pANN element has no cell names and order cannot be recovered")
    }
  }
  if (length(rn) != length(pANN)) {
    stop("pANN/cell-name length mismatch: ", length(pANN), " vs ", length(rn))
  }
  names(pANN) <- rn
  pANN
}

# 单样本双联体检测。设计为自包含函数以便在 PSOCK worker 中运行（worker 是
# 全新 R 进程：不继承父进程的包和全局函数，因此所需库与辅助函数都在内部加载/定义）。
# 返回 list(cls=, pANN=, pK=, n=, status=)；出错时不中断整体运行，status 记录错误。
process_sample_doublets <- function(so, cfg, cache_dir) {
  suppressPackageStartupMessages({
    library(Seurat); library(DoubletFinder)
  })
  g <- as.character(so$df_group[1])   # 组名在拆分时就写进了对象元数据
  pick_pK_local <- function(sweep) {
    ss <- data.frame(
      pK = suppressWarnings(as.numeric(as.character(sweep$pK))),
      BCreal = suppressWarnings(as.numeric(as.character(sweep$BCreal)))
    )
    ss <- ss[!is.na(ss$pK) & !is.na(ss$BCreal), , drop = FALSE]
    agg <- do.call(rbind, lapply(sort(unique(ss$pK)), function(pk) {
      v <- ss$BCreal[ss$pK == pk]
      data.frame(pK = pk, MeanBC = mean(v), VarBC = stats::sd(v)^2)
    }))
    agg$BCmetric <- agg$MeanBC / pmax(agg$VarBC, 1e-12)
    agg$pK[which.max(agg$BCmetric)]
  }
  get_pANN_local <- function(sweep.list, pN, pK, cells) {
    nm <- names(sweep.list)
    parts <- do.call(rbind, strsplit(sub("^pN_", "", nm), "_pK_"))
    pn <- as.numeric(parts[, 1])
    pk <- suppressWarnings(as.numeric(parts[, 2]))
    i <- which(abs(pn - pN) < 1e-9 & abs(pk - pK) < 1e-9)
    if (length(i) != 1) stop("cannot find unique pANN for pN=", pN, " pK=", pK)
    el <- sweep.list[[i]]
    pANN <- el$pANN
    rn <- rownames(el)
    if (is.null(rn)) rn <- names(pANN)
    if (is.null(rn)) rn <- cells[seq_along(pANN)]  # 假定 sweep 顺序 == 对象顺序
    if (length(rn) != length(pANN)) stop("pANN/cell-name length mismatch")
    names(pANN) <- rn
    pANN
  }
  tryCatch({
    cells <- colnames(so)
    n0 <- length(cells)
    # >1 万样本：paramSweep 内部本来就只对 1 万子集算 pANN，但归一化/PCA/距离矩阵
    # 仍按全量跑（1.3 万样本单 worker 峰值 ~5 GB，4 并发必 OOM 杀进程）。预先截到 1 万，
    # pANN 覆盖面与内部行为一致，单 worker 峰值降到 ~1.5 GB。子集外细胞保持
    # "Singlet"（无法标记），与 paramSweep 内部截断等价。
    if (n0 > 10000) {
      set.seed(42)
      so <- subset(so, cells = sample(cells, 10000))
      cells <- colnames(so)
      message("  ", g, ": >10000 cells, pre-subsampled to 10000 for memory safety")
    }
    safe_g <- gsub("[^A-Za-z0-9_-]", "_", g)
    cache <- file.path(cache_dir,
      sprintf("sweep_%s_n%d_pcs%d.rds", safe_g, n0, cfg$integration$npcs))
    if (file.exists(cache)) {
      sweep.list <- readRDS(cache)
    } else {
      so <- NormalizeData(so)
      so <- FindVariableFeatures(so, selection.method = cfg$integration$hvg_method)
      so <- ScaleData(so)
      so <- RunPCA(so, verbose = FALSE)
      sweep.list <- paramSweep(so, PCs = 1:cfg$integration$npcs, sct = FALSE)
      rm(so); gc(verbose = FALSE)
      saveRDS(sweep.list, cache)
    }
    pK <- pick_pK_local(summarizeSweep(sweep.list, GT = FALSE))
    pANN <- get_pANN_local(sweep.list, cfg$qc$doubletfinder$pN, pK, cells)
    nExp <- round(n0 * n0 / 1e6 * cfg$qc$doubletfinder$pN)
    # n² 公式对小样本恒为 0，设 min_rate 地板（默认 0.5%，见 config）
    nExp <- max(nExp, ceiling(n0 * cfg$qc$doubletfinder$min_rate))
    nExp <- min(nExp, floor(n0 * 0.1))          # 保险上限 10%
    cls <- rep("Singlet", length(pANN))
    if (nExp >= 1) {
      cls[order(pANN, decreasing = TRUE)[seq_len(nExp)]] <- "Doublet"
    }
    names(cls) <- names(pANN)   # 必须命名：cls_all[names(cls)] 依赖它，x[NULL]<- 会静默丢弃
    message("  ", g, ": pK=", pK, ", nExp=", nExp, " (", round(100 * nExp / n0, 2), "%)")
    list(cls = cls, pANN = pANN, pK = pK, n = n0, status = "ok")
  }, error = function(e) {
    message("  ", g, ": FAILED — ", conditionMessage(e))
    list(cls = NULL, pANN = NULL, pK = NA_real_, n = ncol(so), status = conditionMessage(e))
  })
}

# 顶层 worker 入口：按组名从磁盘读样本子对象再检测。
# 必须定义在全局环境（clusterExport 只导出函数本体，局部闭包会把整个父环境
# ——包括全量 obj——序列化给 worker，造成内存爆炸）。
run_sample_from_disk <- function(g, cfg, cache_dir) {
  f <- file.path(cache_dir, "samples", paste0(gsub("[^A-Za-z0-9_-]", "_", g), ".rds"))
  process_sample_doublets(readRDS(f), cfg, cache_dir)
}

# 逐样本跑 paramSweep 并分类；把 DF.classifications / DF.pANN / DF.pK 写回对象。
# 支持样本级并行（Windows 用 PSOCK 多进程，见 config qc.doubletfinder.workers）。
run_doubletfinder_bysample <- function(obj, group_col, label = "dataset") {
  cache_dir <- file.path(out, "cache")
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  groups <- sort(unique(as.character(obj@meta.data[[group_col]])))
  message("  doublet detection per sample (", length(groups), " groups by ", group_col, ")")

  # 按样本拆分并落盘：worker 按需从磁盘读自己的小样本，主进程不同时持有全部分割
  # （容器内存受限时，主进程抱 obj + 全部分割是此前 worker 被 OOM 杀的另一半原因）
  sample_dir <- file.path(cache_dir, "samples")
  dir.create(sample_dir, showWarnings = FALSE, recursive = TRUE)
  todo_g <- character(0)
  skipped_small <- character(0)
  n_by_g <- vapply(groups, function(g)
    sum(as.character(obj@meta.data[[group_col]]) == g), numeric(1))
  for (g in groups) {
    n0 <- n_by_g[g]
    if (n0 < 100) {
      message("  ", g, ": ", n0, " cells (<100), skip doublet detection")
      skipped_small <- c(skipped_small, g)
      next
    }
    if (n0 > 10000) {
      message("  ", g, ": ", n0, " cells (>10000) — will flag a 10k subset; ",
              "cells outside the subset cannot be flagged as doublets")
    } else {
      message("  ", g, ": ", n0, " cells")
    }
    so <- subset(obj, cells = colnames(obj)[as.character(obj@meta.data[[group_col]]) == g])
    so$df_group <- g        # worker 里自取组名
    saveRDS(so, file.path(sample_dir, paste0(gsub("[^A-Za-z0-9_-]", "_", g), ".rds")))
    rm(so)
    todo_g <- c(todo_g, g)
  }
  gc(verbose = FALSE)

  workers <- cfg$qc$doubletfinder$workers
  if (is.null(workers) || !is.numeric(workers) || length(workers) != 1) {
    workers <- max(1, min(4, parallel::detectCores(logical = TRUE) - 2))
  }
  workers <- max(1, min(as.integer(workers), length(todo_g)))
  message("  parallel workers: ", workers)

  if (workers > 1) {
    cl <- parallel::makeCluster(workers, outfile = "")
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterSetRNGStream(cl, iseed = 42)
    parallel::clusterExport(cl, c("process_sample_doublets", "run_sample_from_disk"), envir = .GlobalEnv)
    # 包只在每个 worker 启动时加载一次（PSOCK worker 不继承父进程的包）
    invisible(parallel::clusterEvalQ(cl, {
      suppressPackageStartupMessages(library(Seurat))
      suppressPackageStartupMessages(library(DoubletFinder))
      NULL
    }))
    # X = 组名向量（极轻量）；样本子对象由 worker 自磁盘读取
    res <- tryCatch(
      parallel::parLapply(cl, todo_g, run_sample_from_disk, cfg = cfg, cache_dir = cache_dir),
      error = function(e) {
        stop("并行执行失败（worker 进程崩溃，最常见原因是容器/系统内存不足被杀）: ",
             conditionMessage(e),
             "\n对策：① 把 config/config.yaml 里 qc.doubletfinder.workers 降到 2（甚至 1）；",
             "\n② 在 Docker Desktop → Settings → Resources 调大 Memory（建议 ≥12 GB）。",
             "\n已完成的样本有缓存，不会重算。", call. = FALSE)
      })
  } else {
    res <- lapply(todo_g, run_sample_from_disk, cfg = cfg, cache_dir = cache_dir)
  }
  names(res) <- todo_g
  gc(verbose = FALSE)

  # 汇总写回
  cls_all  <- setNames(rep("Singlet", ncol(obj)), colnames(obj))
  pann_all <- setNames(rep(NA_real_, ncol(obj)), colnames(obj))
  pk_all   <- setNames(rep(NA_real_, ncol(obj)), colnames(obj))
  summ <- data.frame(group = c(names(res), skipped_small),
                     stringsAsFactors = FALSE)
  summ$n_cells <- c(vapply(res, function(r) r$n, numeric(1)),
                    vapply(skipped_small, function(g)
                      sum(as.character(obj@meta.data[[group_col]]) == g), numeric(1)))
  summ$pK <- c(vapply(res, function(r) r$pK, numeric(1)), rep(NA_real_, length(skipped_small)))
  summ$n_doublet <- c(vapply(res, function(r) if (is.null(r$cls)) 0L else sum(r$cls == "Doublet"), integer(1)),
                      rep(0L, length(skipped_small)))
  summ$pct_doublet <- round(100 * summ$n_doublet / summ$n_cells, 2)
  summ$status <- c(vapply(res, function(r) r$status, character(1)),
                   rep("skipped_small", length(skipped_small)))
  for (g in names(res)) {
    r <- res[[g]]
    if (!is.null(r$cls)) {
      cls_all[names(r$cls)] <- r$cls
      pann_all[names(r$pANN)] <- r$pANN
      pk_all[names(r$pANN)] <- r$pK
    }
  }
  obj$DF.classifications <- unname(cls_all[colnames(obj)])
  obj$DF.pANN <- unname(pann_all[colnames(obj)])
  obj$DF.pK <- unname(pk_all[colnames(obj)])
  n_dbl <- sum(obj$DF.classifications == "Doublet")
  message("  total doublets: ", n_dbl, " / ", ncol(obj),
          " (", round(100 * n_dbl / ncol(obj), 2), "%)")
  dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
  write.csv(summ, file.path("results/tables", paste0("doublet_summary_", label, ".csv")),
            row.names = FALSE)
  # worker 内的 message 经 outfile 不一定能到控制台，主进程逐样本重打一遍状态，
  # 保证日志里能看到每个样本是 ok 还是 FAILED（排查 0 双联体问题时必需）
  for (i in seq_len(nrow(summ))) {
    message("  [", label, "] ", sprintf("%-30s n=%6d pK=%-7s dbl=%5d (%.2f%%) %s",
      summ$group[i], summ$n_cells[i], as.character(summ$pK[i]),
      summ$n_doublet[i], summ$pct_doublet[i], summ$status[i]))
  }
  obj
}

# ---------------------------------------------------------------------------
# QC（骨膜篇参数）
# ---------------------------------------------------------------------------

qc_one <- function(obj, is_sn = FALSE, label = "dataset") {
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  max_genes <- if (is_sn) cfg$qc$max_genes_snRNA else cfg$qc$max_genes
  max_mt    <- if (is_sn) cfg$qc$max_mt_pct_snRNA else cfg$qc$max_mt_pct
  # 先做显式 keep 掩码：全零时给出可诊断的分位数信息，而不是 Seurat 的 "No cells found"
  keep <- (obj$nFeature_RNA >= cfg$qc$min_genes) &
          (obj$nFeature_RNA <= max_genes) &
          (obj$percent.mt   <= max_mt) &
          (obj$nCount_RNA   >= cfg$qc$min_total_counts)
  keep[is.na(keep)] <- FALSE
  if (sum(keep) == 0) {
    q3 <- function(x) paste(round(as.numeric(quantile(x, c(.01, .5, .99), na.rm = TRUE)), 2), collapse = " / ")
    stop("QC would remove ALL cells [", label, "] — diagnostics:\n",
         "  thresholds: genes [", cfg$qc$min_genes, ", ", max_genes, "]  mt<=", max_mt,
         "  counts>=", cfg$qc$min_total_counts, "\n",
         "  nFeature_RNA 1/50/99%: ", q3(obj$nFeature_RNA), "\n",
         "  percent.mt   1/50/99%: ", q3(obj$percent.mt), "  NA n=", sum(is.na(obj$percent.mt)), "\n",
         "  nCount_RNA   1/50/99%: ", q3(obj$nCount_RNA), "\n",
         "  class(max_genes)=", class(max_genes), " class(max_mt)=", class(max_mt),
         " cells=", ncol(obj))
  }
  obj <- subset(obj, cells = colnames(obj)[keep])
  group_col <- if ("biosample_id" %in% colnames(obj@meta.data)) "biosample_id"
               else if ("sample_id" %in% colnames(obj@meta.data)) "sample_id"
               else "orig.ident"
  obj <- run_doubletfinder_bysample(obj, group_col, label = label)
  obj <- subset(obj, subset = DF.classifications == "Singlet")
  obj
}

# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------

message("== GSE176171 human (snRNA, obesity axis) ==")
hs <- load_GSE176171("Hs"); hs <- qc_one(hs, is_sn = TRUE, label = "GSE176171_Hs")
saveRDS(hs, file.path(out, "GSE176171_Hs_qc.rds"))

message("== GSE176171 mouse (HFD validation) ==")
mm_path <- file.path(raw, "GSE176171", "GSE176171_Mm10X.counts.mtx.gz")
if (file.exists(mm_path)) {
  mm <- load_GSE176171("Mm"); mm <- qc_one(mm, is_sn = TRUE, label = "GSE176171_Mm")
  saveRDS(mm, file.path(out, "GSE176171_Mm_qc.rds"))
} else {
  message("mouse HFD matrix not downloaded (optional; use scripts/00_download_data.sh --with-mouse)")
}

message("== GSE235529 (snRNA, aging axis) ==")
sp <- load_GSE235529(); sp <- qc_one(sp, is_sn = TRUE, label = "GSE235529")
saveRDS(sp, file.path(out, "GSE235529_qc.rds"))

message("== GSE176067 (SVF Drop-seq, reference) ==")
h2 <- tryCatch({ o <- load_GSE176067(); qc_one(o, is_sn = FALSE, label = "GSE176067") },
               error = function(e) { message("GSE176067 skipped: ", e$message); NULL })
if (!is.null(h2)) saveRDS(h2, file.path(out, "GSE176067_qc.rds"))

message("== GSE155960 (scRNA SVF, support) ==")
h1 <- tryCatch({ o <- load_GSE155960(); qc_one(o, is_sn = FALSE, label = "GSE155960") },
               error = function(e) { message("GSE155960 skipped: ", e$message); NULL })
if (!is.null(h1)) saveRDS(h1, file.path(out, "GSE155960_qc.rds"))

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
writeLines(capture.output(sessionInfo()), "results/tables/sessionInfo_R_01.txt")
