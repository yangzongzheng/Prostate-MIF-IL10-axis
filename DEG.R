library(Seurat)
library(dplyr)
library(MuDataSeurat)

workdir <- "/data/User/yangzongzheng/project/PCa_public/Results/immune_environment/DEG/"
setwd(workdir)

obj <- ReadH5AD('/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5ad')
Idents(obj) <- 'subtype'
obj <- subset(obj, ident = c('C0_MatureB_FCRL3', 'C1_ILB_GPR183', 'C2_ActivatedB_CD69','C3_PrecursorB_CD19', 'C4_PlasmaB_MZB1',
                             'C5_ActivatedB_CD86', 'C6_ProgenitorB_CD34'))
Idents(obj) <- 'Source'
obj <- subset(obj, ident = c('BMT','Tumor','Adjacent'))
# 设置分组
obj@meta.data$Source <- factor(obj@meta.data$Source)
Idents(obj) <- obj@meta.data$Source


# 差异基因检测
markers_all <- FindAllMarkers(object = obj, assay = DefaultAssay(obj), only.pos = FALSE,
                              min.pct = 0.1, logfc.threshold = 0.25, test.use = "wilcox") %>%
  filter(p_val_adj < 0.05) %>%
  rename(log2FC = avg_log2FC, padj = p_val_adj, pct_in = pct.1, pct_out = pct.2)

# 一行计算各组平均表达量
avg_expr <- AverageExpression(object = obj, assays = DefaultAssay(obj), group.by = "Source", return.seurat = FALSE)$RNA

# 转为数据框并合并
avg_expr_df <- as.data.frame(avg_expr) %>% tibble::rownames_to_column("gene")
results_table <- markers_all %>%
  select(gene, cluster, log2FC, padj) %>%
  left_join(avg_expr_df, by = "gene")

# 导出
write.csv(results_table, "B_Source_DEG_with_avgexpr.csv", row.names = FALSE, quote = FALSE)
