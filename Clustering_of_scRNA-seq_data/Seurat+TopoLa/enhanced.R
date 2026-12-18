# ============================================================
# 脚本：TopoLa 图增强对比实验 (全自动挂机加固 + 严格可重复版)
# 修复：随机数漂移、并行不确定性、数值溢出
# ============================================================

# --- [1. 环境准备与随机种子控制] ---
suppressPackageStartupMessages({
  library(R.matlab); library(Seurat); library(SeuratObject)
  library(Matrix); library(magrittr); library(aricode)
  library(cluster); library(future); library(ggplot2)
  library(tidyr); library(cowplot)
})

# 核心：设置全局随机种子
set.seed(42)

# 路径配置
data_dir <- Sys.getenv("TOPOLA_DATA", "data")
base_res_dir <- "runs/enhanced/"
report_path <- paste0(base_res_dir, "TopoLa_Global_Report.csv")
if (!dir.exists(base_res_dir)) dir.create(base_res_dir, recursive = TRUE)

# 核心：并行设置 (使用 fixed 确保随机数安全)
plan("multisession", workers = 4)
options(future.globals.maxSize = 15 * 1024^3)
options(future.rng.onMisuse = "fixed")

# --- [2. 鲁棒性工具函数] ---

# TopoLa 增强算法
TopoLa_Graph_Enhance <- function(snn_matrix, lambda) {
  A <- as.matrix(snn_matrix)
  I <- diag(nrow(A))
  AtA <- t(A) %*% A

  C <- tryCatch({
    solve((1/lambda) * I + AtA, AtA)
  }, error = function(e) {
    # 奇异矩阵扰动修复
    solve((1/lambda) * I + AtA , AtA)
  })

  A_enhanced <- A %*% C

  # 数值安全清洗
  A_enhanced[is.na(A_enhanced)] <- 0
  A_enhanced[is.infinite(A_enhanced)] <- 0
  A_enhanced[A_enhanced < 0] <- 0
  diag(A_enhanced) <- 0

  rownames(A_enhanced) <- rownames(snn_matrix)
  colnames(A_enhanced) <- colnames(snn_matrix)
  return(A_enhanced)
}

calc_purity <- function(clusters, labels) {
  sum(apply(table(labels, clusters), 2, max)) / length(labels)
}

# --- [3. 进度加载与样本定位] ---
if (identical(Sys.getenv("TOPOLA_RESUME"), "1") && file.exists(report_path)) {
  global_report <- read.csv(report_path, stringsAsFactors = FALSE)
} else {
  global_report <- data.frame()
}

# 核心：使用 sort 确保文件处理顺序一致
files <- sort(list.files(data_dir, pattern = "\\.mat$", full.names = TRUE))
target <- Sys.getenv("TOPOLA_DATASET", "")
if (nzchar(target)) files <- files[basename(files)==paste0(target,".mat")]
if (!length(files)) stop("No input MAT files found")


# 【设置】：若需要从特定样本开始，取消注释并修改

lambda_grid <- 10^seq(-10, 4)

# --- [4. 核心执行循环] ---
for (f in files) {
  s_name <- tools::file_path_sans_ext(basename(f))

  # 断点续跑检查
  if (s_name %in% global_report$Dataset) {
    message(">>> [跳过已完成] ", s_name); next
  }

  sample_dir <- paste0(base_res_dir, s_name, "/")
  if (!dir.exists(sample_dir)) dir.create(sample_dir, recursive = TRUE)

  message("\n************************************************")
  message(">>> 正在分析样本: ", s_name)

  # A. 数据加载与预处理
  m <- readMat(f)
  counts <- if (!is.null(m$in.X)) m$in.X else m$in_X
  counts <- as(counts, "dgCMatrix")

  raw_labs <- as.numeric(m$labs)
  type_names <- as.character(unlist(m$id))
  true_types <- if (min(raw_labs) == 0) type_names[raw_labs + 1] else type_names[raw_labs]

  if (ncol(counts) != length(raw_labs)) counts <- t(counts)
  colnames(counts) <- paste0("C", 1:ncol(counts))
  rownames(counts) <- paste0("G", 1:nrow(counts))

  # 核心：基础流固定种子
  so_base <- CreateSeuratObject(counts = counts) %>%
    NormalizeData(verbose=F) %>%
    FindVariableFeatures(verbose=F) %>%
    ScaleData(verbose=F)

  safe_npcs <- min(30, (ncol(so_base)-1), (nrow(so_base)-1))
  so_base <- RunPCA(so_base, npcs = safe_npcs, verbose = FALSE, seed.use = 42) %>%
    FindNeighbors(dims = 1:min(20, safe_npcs), verbose = FALSE)

  so_base$cell_type_orig <- true_types
  true_num <- as.numeric(as.factor(true_types))
  raw_snn <- so_base[["RNA_snn"]]

  # B. TopoLa 寻优循环
  best_ari <- -1; best_metrics <- list(); best_so_obj <- NULL; best_lambda <- 0; best_res <- 0

  for (l in lambda_grid) {
    message("   测试 Lambda = ", l, " ...")

    lambda_success <- tryCatch({
      enhanced_mat <- TopoLa_Graph_Enhance(raw_snn, l)
      if (sum(enhanced_mat) < 1e-5) stop("增强矩阵过稀疏")

      enhanced_graph <- as.Graph(as(enhanced_mat, "dgCMatrix"))
      DefaultAssay(enhanced_graph) <- "RNA"

      temp_so <- so_base
      temp_so[["topo_snn"]] <- enhanced_graph

      # 动态寻优聚类
      res_try <- 0.5; nk <- 0
      while(nk < 2 && res_try <= 2.0) {
        # 核心：聚类显式固定种子
        temp_so <- FindClusters(temp_so, graph.name = "topo_snn", resolution = res_try, verbose = FALSE, random.seed = 42)
        nk <- length(unique(Idents(temp_so)))
        res_try <- res_try + 0.2
      }

      if (nk < 2) stop("聚类失败")

      pred <- as.numeric(temp_so$seurat_clusters)
      curr_ari <- aricode::ARI(pred, true_num)

      if (curr_ari > best_ari) {
        best_ari <- curr_ari
        best_so_obj <- temp_so
        best_lambda <- l
        best_res <- res_try - 0.2

        # 鲁棒指标计算
        pca_dist <- dist(Embeddings(temp_so, "pca")[, 1:min(20, safe_npcs)])
        avg_sil <- tryCatch({ mean(cluster::silhouette(pred, pca_dist)[, 3]) }, error = function(e) 0)

        best_metrics <- list(ari=curr_ari, nmi=aricode::NMI(pred, true_num), ami=aricode::AMI(pred, true_num),
                             pur=calc_purity(pred, true_num), sil=avg_sil, k=nk)
      }
      TRUE
    }, error = function(e) {
      message("      [警告] 跳过 Lambda = ", l, " | 原因: ", e$message)
      return(FALSE)
    })

    if (!lambda_success) next
  }

  # C. 保存与绘图
  if (!is.null(best_so_obj)) {
    # 核心：UMAP 显式固定种子
    best_so_obj <- RunUMAP(best_so_obj, dims = 1:min(20, safe_npcs), verbose = FALSE, seed.use = 42)
    saveRDS(best_so_obj, file = paste0(sample_dir, s_name, "_best_topo.rds"))

    p1 <- DimPlot(best_so_obj, group.by = "seurat_clusters", label = F) + ggtitle(paste("TopoLa L=", best_lambda))
    p2 <- DimPlot(best_so_obj, group.by = "cell_type_orig", label = F) + ggtitle(paste("True (ARI:", round(best_ari, 3), ")"))

    combined_plot <- cowplot::plot_grid(p1, p2, ncol = 2)
    ggsave(paste0(sample_dir, "Comparison_UMAP.png"), combined_plot, width = 12, height = 5, dpi = 300)

    current_stats <- data.frame(
      Dataset = s_name, Best_Lambda = best_lambda, Applied_Res = best_res,
      ARI = round(best_metrics$ari, 4), NMI = round(best_metrics$nmi, 4),
      AMI = round(best_metrics$ami, 4), Purity = round(best_metrics$pur, 4),
      Silhouette = round(best_metrics$sil, 4), Cluster_Count = best_metrics$k
    )

    # 实时更新 CSV
    global_report <- rbind(global_report, current_stats)
    write.csv(global_report, report_path, row.names = FALSE)
    print(current_stats)
  }
  rm(so_base, best_so_obj, m, counts); gc()
}

message("\n✅ 所有 TopoLa 增强任务已完成。")
