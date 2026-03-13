library(tidyverse)
library(Seurat)
library(ggplot2)
library(dplyr)
library(MuDataSeurat)
library(reticulate)
library(Matrix)
library(reshape2)
library(ComplexHeatmap)
library(cowplot)
library(rstatix)

setwd("/hsfscqjf1/ST_CQ/P23Z28400N0255/yangzongzheng/PCa_public/Results/UMAP/subtype/B_Plasma/figures/DEG/res_1.0/")

obj <- ReadH5AD('/hsfscqjf1/ST_CQ/P23Z28400N0255/zhangqian/prjPhD_PCA/result/1.2_merge/subtype/B_Plasma_umap.h5ad')
Idents(obj) <- 'leiden_res_1.00'
obj <- subset(obj, ident = c("1", "2","3"))

colnames(obj@meta.data)
str(obj)
unique(obj@meta.data$leiden_res_1.00)
# 定义要比较的细胞类型
target_groups <- c("1", "2","3")
# c("0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12")

# 确保目标组在对象中的存在
existing_groups <- unique(obj@meta.data$leiden_res_1.00)
target_groups <- intersect(target_groups, existing_groups)

# 将目标组设置为当前身份标识
Idents(obj) <- obj@meta.data$leiden_res_1.00

# 找到与指定组之间的差异基因
find_diff_genes <- function(obj, target_group) {
  # 获取所有细胞类型
  all_groups <- unique(Idents(obj))  # 使用 Idents 函数获取身份标识
  
  results_list <- list()
  
  # 移除目标组
  comparison_groups <- setdiff(all_groups, target_group)
  
  # 计算目标组与其他组的差异基因
  if (length(comparison_groups) > 0) {
    markers <- FindMarkers(obj, ident.1 = target_group, ident.2 = comparison_groups, test.use = "wilcox")
    
    # 检查是否有差异基因结果
    if (nrow(markers) > 0) {
      markers <- markers %>%
        mutate(gene = rownames(markers)) %>%
        select(gene, log2FC = avg_log2FC, p_val = p_val, p_val_adj = p_val_adj)
      
      # 假设使用 avg_log2FC 作为表达值（如需替换请自行调整）
      markers$expression <- markers$log2FC  # 或者使用其他列替代
      
      # 添加组名信息
      markers$target_group <- target_group  # 添加目标组信息
      return(markers)
    }
  }
  
  return(NULL)  # 如果没有差异基因，返回 NULL
}

# 创建一个空的结果列表
all_results <- list()

# 计算每个目标组与其他组的差异基因
for (target in target_groups) {
  diff_genes <- find_diff_genes(obj, target)
  
  if (!is.null(diff_genes)) {
    all_results[[target]] <- diff_genes
  }
}

# 分别保存每个目标组的结果为 CSV 文件
for (target in target_groups) {
  if (!is.null(all_results[[target]])) {
    write.csv(all_results[[target]], 
              file = paste0(target, "_differential_genes_results.csv"), 
              row.names = FALSE)
  }
}