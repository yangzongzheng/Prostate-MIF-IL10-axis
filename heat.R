library(stringr)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(openxlsx)
library(ggpubr)
library(car)
library(Seurat)
library(limma)
library(pheatmap)
library(grid)
library(MuDataSeurat)
library(psych)     # 用于 corr.test
library(tidyr)     # 用于数据透视

workdir <- "/data/User/yangzongzheng/project/PCa_public/Results/immune_environment/correlation/"
setwd(workdir)

obj <- ReadH5AD('/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5ad')
colnames(obj@meta.data)
# # 合并单细胞数据
# obj <- merge(x = obj1, y = list(obj2, obj3))
unique(obj@meta.data$subtype)
# 构建免疫数据的元数据（仅包含免疫亚型、样本和来源信息）
immune_meta <- data.frame(
  immune_group = obj@meta.data$immune_group, 
  sample = obj@meta.data$sample, 
  source = obj@meta.data$Source,
  stringsAsFactors = FALSE
)

# 4.1 计算每个样本中各免疫亚型的相对丰度
relative_abundance <- table(immune_meta$source, immune_meta$immune_group)
relative_abundance <- prop.table(relative_abundance, 1)  # 每行（样本）标准化为比例

# 处理缺失值（NA/NaN/Inf）
relative_abundance[is.na(relative_abundance)] <- 0
relative_abundance[!is.finite(relative_abundance)] <- 0

# 对数据进行标准化（Z-score），方便计算相关性
relative_abundance_scaled <- scale(relative_abundance)

# 计算免疫亚型之间的皮尔逊相关性矩阵
cor_matrix <- cor(relative_abundance_scaled, method = "pearson")

# 保存免疫亚型相关性热图为 PDF
pdf("source_group_correlation_clustermap.pdf", width = 3, height = 3)
p1 <- pheatmap(
  cor_matrix,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  main = "Correlation of Immune Types Across Samples",
  color = colorRampPalette(c("blue", "white", "red"))(50),
  silent = FALSE
)
print(p1)
dev.off()

# 4.2 利用 table 统计每个样本中各免疫亚型的数量，再计算相对丰度
immune_count <- table(immune_meta$source, immune_meta$immune_group)
immune_abundance <- prop.table(immune_count, 1)

# 转换为矩阵格式，并转置（使行代表免疫亚型，列代表样本）
# 确保矩阵结构正确：行=免疫亚型，列=样本
immune_abundance_matrix <- as.matrix(immune_abundance)
immune_abundance_matrix <- t(immune_abundance_matrix)

# 添加伪计数（避免 log(0)）
immune_abundance_clr <- immune_abundance_matrix + 1e-6

# 自定义 CLR 函数（按列处理样本）
clr_transform <- function(x) {
  geo_mean <- exp(mean(log(x)))  # 计算几何平均
  log(x / geo_mean)              # CLR 转换
}

# 按列（样本）应用 CLR 转换，保持行=亚型，列=样本
immune_abundance_matrix <- apply(immune_abundance_clr, 2, clr_transform)
# 定义通用缩放函数（直接输入目标范围）
scale_to_range <- function(x, new_min, new_max) {
  old_min <- min(x)
  old_max <- max(x)
  if (old_max == old_min) return(rep(new_min, length(x)))  # 处理全零行
  ( (x - old_min) / (old_max - old_min) ) * (new_max - new_min) + new_min
}
\

# ------------------------------
# 5. 第二部分绘图：基于免疫亚型数据的共现相关性及患者热图
# ------------------------------

# 5.1 计算每个样本中各免疫亚型的细胞数及比例
immune_counts <- immune_meta %>%
    group_by(sample, immune_type) %>%
    summarise(count = n(), .groups = "drop")
total_counts <- immune_meta %>%
    group_by(sample) %>%
    summarise(total_count = n(), .groups = "drop")
merged_df2 <- left_join(immune_counts, total_counts, by = "sample")
merged_df2 <- merged_df2 %>% mutate(proportion = count / total_count)

# 将相对丰度转换为宽格式矩阵（行：样本，列：免疫亚型）
normalized_matrix <- merged_df2 %>%
    select(sample, immune_type, proportion) %>%
    spread(key = immune_type, value = proportion)
normalized_matrix[is.na(normalized_matrix)] <- 0

# 5.2 计算免疫亚型之间的皮尔逊相关性（基于样本的比例）
# 注意：normalized_matrix 第一列为 sample 信息，因此用 -1 列
corr_result <- corr.test(as.matrix(normalized_matrix[, -1]), method = "pearson")

# 保存免疫共现相关性热图（7 类聚类）为 PDF
esult <- pheatmap(
  corr_result$r, 
  cutree_cols = 6,
  cutree_rows = 6, 
  clustering_method = "ward.D2", 
  display_numbers = FALSE, 
  color = colorRampPalette(c("#2166AC", "white", "#B1182B"))(100),
  main = "Immune Co-occurrence Correlation",
  silent = FALSE
)
row_clusters <- cutree(heatmap_result$tree_row, k = 6)

# 保存免疫共现相关性热图（4 类聚类并添加注释）为 PDF
pdf("immune_cooccurrence_correlation_7clusters_annotation.pdf", width = 10, height = 10)
p4 <- pheatmap(
  corr_result$r, 
  cutree_cols = 6, 
  cutree_rows = 6, 
  clustering_method = "ward.D2", 
  display_numbers = FALSE, 
  color = colorRampPalette(c("#2166AC", "white", "#B1182B"))(100), 
  main = "Immune Co-occurrence Correlation (7 clusters)", 
  annotation_row = data.frame(Cluster = as.factor(row_clusters)),
  silent = FALSE
)
print(p4)
dev.off()

# 将 normalized_matrix 转换为数据框，行名设为 sample
pdata <- as.data.frame(normalized_matrix)
rownames(pdata) <- pdata$sample
pdata <- pdata[, -1]  # 删除 sample 列

# 转置后，行表示免疫亚型，列表示样本
pdata_t <- t(pdata)

# 构建免疫亚型的行注释，利用前面获得的 row_clusters
# 注意：row_clusters 的命名需与 pdata_t 的行名一致
immune_type_anno <- data.frame(Cluster = as.factor(row_clusters))
immune_type_anno <- immune_type_anno[rownames(pdata_t), , drop = FALSE]

# 构建样本（列）注释，利用 immune_meta 中的 sample 与 source 信息
sample_info <- unique(immune_meta[, c("sample", "source")])
sample_info$sample <- as.character(sample_info$sample)
sample_info$source <- as.character(sample_info$source)
rownames(sample_info) <- sample_info$sample

# 保证 sample_info 包含 pdata_t 中所有样本的注释
all_samples <- colnames(pdata_t)
missing_samples <- setdiff(all_samples, rownames(sample_info))
if(length(missing_samples) > 0){
  missing_df <- data.frame(source = rep("Unknown", length(missing_samples)),
                           row.names = missing_samples,
                           stringsAsFactors = FALSE)
  sample_info <- rbind(sample_info, missing_df)
}
# 按 pdata_t 的列顺序调整 sample_info（使用 drop = FALSE 保持为 data frame）
sample_info <- sample_info[all_samples, , drop = FALSE]

# 保存患者免疫亚型热图为 PDF
pdf("patient_immune_type_heatmap.pdf", width = 10, height = 10)
p5 <- pheatmap(
  pdata_t, 
  annotation_row = immune_type_anno,  # 行（免疫亚型）注释
  annotation_col = sample_info,         # 列（样本）注释
  annotation_colors = list(source = source_colors),
  clustering_method = "ward.D2",         # 使用 ward.D2 聚类
  display_numbers = FALSE,
  color = colorRampPalette(c("white", "#B1182B"))(100),
  main = "Patient Immune Type Heatmap",
  cluster_rows = TRUE, 
  cluster_cols = TRUE,
  show_rownames = TRUE, 
  show_colnames = FALSE,
  silent = FALSE
)
print(p5)
dev.off()

# 1. 计算相关性矩阵并绘图（silent = TRUE，返回对象）
heatmap_result <- pheatmap(
  cor_matrix,
  cutree_cols = 6,
  cutree_rows = 6,
  clustering_method = "ward.D2",
  silent = TRUE
)

# 2. 提取列树（immune subtype）上的 6 个簇
immune_type_clusters <- cutree(heatmap_result$tree_col, k = 6)

# 3. 根据 obj@meta.data$subtype 给每个细胞赋簇号
obj@meta.data$immune_cluster <- immune_type_clusters[
  as.character(obj@meta.data$subtype)
]
library(SeuratDisk)

# 1. 确保目录存在
dir.create(
  "/data/User/yangzongzheng/project/PCa_public/data",
  showWarnings = FALSE, recursive = TRUE
)

# 4. 保存为 h5Seurat 并转换
SaveH5Seurat(
  obj,
  filename  = "/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5Seurat",
  overwrite = TRUE
)

# 5a. 方法一：Convert()
Convert(
  source    = "/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5Seurat",
  dest      = "/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5ad",
  overwrite = TRUE
)
