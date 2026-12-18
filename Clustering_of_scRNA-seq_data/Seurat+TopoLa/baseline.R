# ============================================================
# 脚本功能：单细胞独立处理 + 动态分辨率寻优 (严格可重复版)
# 评价指标：ARI, NMI, AMI, Purity, Silhouette
# ============================================================

# --- [1. 环境准备与随机种子控制] ---
suppressPackageStartupMessages({
  library(R.matlab)
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(magrittr)
  library(aricode)
  library(cluster)
  library(future)
})

# 核心：设置全局随机种子，确保基础 R 生成随机数的一致性
set.seed(42)

# 资源配置
plan("multisession", workers = 4)
# 核心：确保并行环境下的随机数生成是可预测的 (避免使用 "ignore")
options(future.rng.onMisuse = "fixed")
options(future.globals.maxSize = 10 * 1024^3) # 10GB

data_dir <- Sys.getenv("TOPOLA_DATA", "data")
base_res_dir <- "runs/baseline/"
if (!dir.exists(base_res_dir)) dir.create(base_res_dir, recursive = TRUE)

# 核心：使用 sort 确保在任何系统下处理文件的顺序完全一致
files <- sort(list.files(data_dir, pattern = "\\.mat$", full.names = TRUE))
target <- Sys.getenv("TOPOLA_DATASET", "")
if (nzchar(target)) files <- files[basename(files)==paste0(target,".mat")]
if (!length(files)) stop("No input MAT files found")

if (length(files) == 0) stop("未找到 .mat 文件！")

global_report <- data.frame()

# 工具函数：计算 Purity
calc_purity <- function(clusters, labels) {
  sum(apply(table(labels, clusters), 2, max)) / length(labels)
}

# --- [2. 核心独立处理循环] ---
for (f in files) {
  s_name <- tools::file_path_sans_ext(basename(f))
  sample_dir <- paste0(base_res_dir, s_name, "/")
  if (!dir.exists(sample_dir)) dir.create(sample_dir)

  message("\n************************************************")
  message(">>> 正在处理样本: ", s_name)

  # A. 读取与映射
  m <- readMat(f)
  counts <- if (!is.null(m$in.X)) m$in.X else m$in_X
  raw_labs <- as.numeric(m$labs)
  type_names <- as.character(unlist(m$id))
  true_types <- if (min(raw_labs) == 0) type_names[raw_labs + 1] else type_names[raw_labs]

  # B. 维度对齐与稀疏化
  n_cells <- length(raw_labs)
  if (nrow(counts) == n_cells) counts <- t(counts)
  sparse_m <- as(counts, "dgCMatrix")
  rm(m, counts); gc()

  # C. 创建对象
  colnames(sparse_m) <- paste0(s_name, "_C", 1:n_cells)
  if (is.null(rownames(sparse_m))) rownames(sparse_m) <- paste0("Gene-", 1:nrow(sparse_m))
  so <- CreateSeuratObject(counts = sparse_m, project = s_name)
  so$cell_type_orig <- true_types
  rm(sparse_m); gc()

  # D. 运行基础流 (标准化、PCA、构建图)
  # 核心：RunPCA 显式设置种子
  message(">>> 正在运行标准化与图构建...")
  so <- NormalizeData(so, verbose = FALSE) %>%
    FindVariableFeatures(nfeatures = 2000, verbose = FALSE) %>%
    ScaleData(verbose = FALSE) %>%
    RunPCA(npcs = 30, verbose = FALSE, seed.use = 42) %>%
    FindNeighbors(dims = 1:20, verbose = FALSE)

  # E. --- [动态分辨率自适应模块] ---
  # 目标：自动增加分辨率，直到分出至少 2 个群
  current_res <- 0.5  # 起始分辨率
  n_k <- 0
  max_res <- 2.5      # 设定上限防止死循环

  message(">>> 正在寻找合适的分辨率以切分图结构...")
  while (n_k < 2 && current_res <= max_res) {
    # 核心：FindClusters 显式设置种子
    so <- FindClusters(so, resolution = current_res, algorithm = 1, verbose = FALSE, random.seed = 42)
    n_k <- length(unique(Idents(so)))

    if (n_k < 2) {
      message(sprintf("    [尝试] Res = %.1f 无法切分数据 (K=1)，正在增加分辨率...", current_res))
      current_res <- current_res + 0.2
    }
  }

  # 核心：RunUMAP 显式设置种子
  so <- RunUMAP(so, dims = 1:20, verbose = FALSE, seed.use = 42)

  # F. --- [评价指标计算] ---
  message(sprintf(">>> 最终选定 Res = %.1f，分出 %d 个聚类。正在计算指标...", current_res, n_k))
  pred <- as.numeric(so$seurat_clusters)
  true <- as.numeric(as.factor(so$cell_type_orig))

  ari_v <- aricode::ARI(pred, true)
  nmi_v <- aricode::NMI(pred, true)
  ami_v <- aricode::AMI(pred, true)
  pur_v <- calc_purity(pred, true)

  # 内部指标 (此时已确保 n_k >= 2)
  pca_dist <- dist(Embeddings(so, "pca")[, 1:20])
  sil_obj  <- cluster::silhouette(pred, pca_dist)
  avg_sil  <- mean(sil_obj[, 3])

  # G. --- [结果导出与绘图] ---
  current_stats <- data.frame(
    Dataset = s_name,
    Applied_Res = current_res,
    ARI = round(ari_v, 4),
    NMI = round(nmi_v, 4),
    AMI = round(ami_v, 4),
    Purity = round(pur_v, 4),
    Silhouette = round(avg_sil, 4),
    Cluster_Count = n_k
  )
  global_report <- rbind(global_report, current_stats)
  print(current_stats)

  # 绘图逻辑
  p1 <- DimPlot(so, group.by = "seurat_clusters", label = FALSE) +
    ggtitle(paste("Louvain | Res:", current_res, "| K:", n_k))
  p2 <- DimPlot(so, group.by = "cell_type_orig", label = FALSE) +
    ggtitle(paste("Ground Truth | ARI:", round(ari_v, 3)))

  ggsave(paste0(sample_dir, "umap_adaptive.png"), p1 + p2, width = 14, height = 6, dpi = 300)
  saveRDS(so, file = paste0(sample_dir, s_name, "_final.rds"))

  # H. 彻底释放内存
  rm(so, pca_dist, sil_obj, p1, p2); gc()
}

# 3. 输出报表
write.csv(global_report, file = paste0(base_res_dir, "DYNAMIC_RES_METRICS_REPORT.csv"), row.names = FALSE)
message("\n[任务完成] 请在 DYNAMIC_RES_METRICS_REPORT.csv 查看自适应后的表现。")
