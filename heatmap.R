library(Seurat)
library(dplyr)
library(pheatmap)
library(scales) 
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(viridis)#渐变色
library('MuDataSeurat')
# 设置工作目录
workdir <- "/data/User/yangzongzheng/project/PCa_public/Results/celltype/marker_gene/"
setwd(workdir)

obj <- ReadH5AD('/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5ad')
# colnames(obj@meta.data)
# str(obj)
# 设置标识符并子集化数据
obj@meta.data$subtype <- as.factor(as.character(obj@meta.data$subtype))
obj@meta.data$subtype <- factor(obj@meta.data$subtype, levels= c("C0_Early_Myeloid", "C6_ProgenitorB_CD34", "C1_pDC_CLEC4C", "C2_Neutro_MPO", "C8_Marco_ILR2",
    "C3_PrecursorB_CD19", "C0_MatureB_FCRL3", "C2_CD4_NaiveT_SELL", "C3_CD8_CTL_KLRG1", "NK",
    "C2_ActivatedB_CD69", "C1_ILB_GPR183", "C5_ActivatedB_CD86",
    "Mast", "C0_CD8_CTL_KLRC1", "C5_CD4_Treg_FOXP3", "C1_CD4_Th17_IL17A", "C4_CD8_CTL_GZMK",
    "C5_DC_CLEC9A", "C10_Osteoclasts_ACP5", "C4_Marco_TNF", "C7_Langerhans_CD207",
    "C3_Mono_FCGR3A", "C9_Marco_IL1B", "C4_PlasmaB_MZB1", "C6_DC_CCR7"))
#### 重新定义基因列表（六大 group 合并）

genes_of_interest <- c(
  # group 1
  'CD34',"CLEC4C","IL3RA","LILRA4","GZMB","IRF7",'IRF8',"IL3RA","BCL11A",
  "IRF4","SELL","HMGB2","MKI67","MPO","ELANE",
  # group 2
  "CD38","IKZF2","STMN1","PAX5","FCRL1","IKZF2","IL4R","TCF7","KLRG1","NKG7",
  "KLRD1","TBX21",
  # group 3
  "CCR7","MS4A1","CD19","IGHM","CXCR5","CXCR4","CD74",
  # group 4
  'CPA3','KIT','TPSAB1','TPSB2',"KLRC1","FOXP3","IL2RA","CTLA4","TIGIT",
  "LAYN","CCR6","GZMK",
  # group 5
  "CD68","ITGB1","CD14","CCL3","FABP5","SPP1","NRP1","CD207","ITGAX","MMP9",
  "SPP1","CTSK","ACP5","RAB13","CCL3L1","CD86","CD1C","CD1E",
  # group 6
  "CKB","FCGR3A","TCF7L2","LYN","CCL20","MZB1","SSR4","SEC11C","CD27",
  "IGHG1","IGHG2","IGHG3","IGHG4","SLAMF7","JCHAIN","XBP1","MIF"
)
genes_of_interest <- unique(genes_of_interest)

# 提取表达基因
expressed_genes <- rownames(GetAssayData(obj, assay = "RNA", slot = "counts"))
genes_of_interest_present <- intersect(genes_of_interest, expressed_genes)

# 平均表达矩阵
average_expression <- AverageExpression(
  obj, 
  features = genes_of_interest_present,
  group.by = "subtype",
  return.seurat = TRUE
)
mat <- average_expression$RNA@data

# 缩放到 -1 至 1
scale_to_range <- function(x, new_min = -1, new_max = 1) {
  old_min <- min(x, na.rm = TRUE)
  old_max <- max(x, na.rm = TRUE)
  scaled <- (x - old_min) / (old_max - new_min) * (new_max - new_min) + new_min
  return(scaled)
}

mat <- t(apply(mat, 1, scale_to_range))

# 重新定义 highlight_genes（六大 group 合并）
highlight_genes <- c(
  # group 1
  'CD34',"CLEC4C", "IL3RA", "LILRA4", "GZMB","MPO",
  # group 2
  "CD38","STMN1","PAX5","FCRL1", "IL4R","KLRG1","NKG7",
  # group 3
  "CCR7","MS4A1","CD19",
  # group 4
  'CPA3', 'KIT',"FOXP3", "IL2RA", "LAYN", "CCR6","GZMK",
  # group 5
  "SPP1","NRP1","MMP9", "CTSK", "ACP5", "RAB13",
  # group 6
  "MZB1", "SEC11C", "CD27", "XBP1","MIF"
)

highlight_genes <- unique(highlight_genes)

# 高亮标注基因
highlight_indices <- which(rownames(mat) %in% highlight_genes)

row_anno <- rowAnnotation(
  gene_mark = ComplexHeatmap::anno_mark(
    at = highlight_indices,
    labels = rownames(mat)[highlight_indices]
  )
)

# 直接画，无列注释（你要求去掉 top_annotation)
pdf("tumor_Heatmap_SIXsubtype_DEG_cluster_columns.pdf", width = 8, height = 8)

p <- ComplexHeatmap::Heatmap(
  mat,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  col = plasma(50),
  show_row_names = FALSE,
  show_column_names = TRUE,
  right_annotation = row_anno
)

print(p)
dev.off()
