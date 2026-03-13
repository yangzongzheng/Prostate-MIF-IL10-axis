library(Seurat)
library(dplyr)
library(pheatmap)
library(scales) 
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library('MuDataSeurat')
# 设置工作目录
workdir <- "/data/User/yangzongzheng/project/PCa_public/Results/immune_environment/DEG/figures/"
setwd(workdir)

obj <- ReadH5AD('/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5ad')
# colnames(obj@meta.data)
# str(obj)
# 设置标识符并子集化数据
Idents(obj) <- 'immune_group'
obj <- subset(obj, ident = c('1','2','3','4','5','6'))
obj@meta.data$CellType <- as.factor(as.character(obj@meta.data$CellType))
obj@meta.data$CellType <- factor(obj@meta.data$CellType, levels= c('1','2','3','4','5','6'))
# 读取 DEG 数据
group_DEG <- read.csv("/data/User/yangzongzheng/project/PCa_public/Results/immune_environment/DEG/unique_genes_exclusive.csv")

# 提取 HPV_P 和 HPV_N 的基因列表
genes_of_NBS_Unique <- group_DEG$group1
genes_of_NBK_Unique <- group_DEG$group2
genes_of_NDK_Unique <- group_DEG$group3
genes_of_TBS_Unique <- group_DEG$group4
genes_of_TBK_Unique <- group_DEG$group5
genes_of_TDK_Unique <- group_DEG$group6

# 提取 genes_of_interest 的表达数据
genes_of_interest <- unique(c(genes_of_NBS_Unique, genes_of_NBK_Unique, genes_of_NDK_Unique, genes_of_TBS_Unique, genes_of_TBK_Unique, genes_of_TDK_Unique))
print(genes_of_interest)
genes_of_interest <- c("DIO2","ATP13A4","KRTDAP","KRT10","GJB6","KRT1","TMEM45A","MLIP","SLC16A10","TMEM154","EPHA4","FAAH2","ABLIM1","HSPB1",
                       "DUOXA1","CLINT1","ERBB3","PLXDC2","MPP7","ZSWIM8","DUOX1","TMEM79","FARP2","EVPL","CDH1","LPIN3","ERBB2","KREMEN1","HSD17B4","MAML3","TTTY14","LLGL2","SLC27A4","MAPK14","PLA2R1",
                       "TRIM29","NIPAL2","STXBP5","ELL2","BICDL1","TACC2","PAWR","DAPK2","AUTS2","EEA1","GPT2","MYCBP2","EPB41","STAT3","FOXN3","FLNB","DSC3","HIBCH","STIM1","ME1","PERP","KRT6B","KRT6C","KRT16","LYPD3","TUT7","DOCK9","TIAM1","NPEPPS","FBXL20",
                       "KLK5","HEPHL1","FAM25A","UPP1","MXD1","LIPE-AS1","ERO1A","TRPV3","KIF13B","UBC","KRT80","PPARD","ANXA1","NT5C2","KDM7A","CSNK1E","ARHGEF18","ITPKC",
                       "THSD4","C12orf75","BNC2","ANTXR1","FAM118A","CACNB4","AOPEP","TENM4","HIVEP3","WWOX","ST5","TNS4","MEIS2","STAG1","FOXP1",
                       "DTNB","PACS1","MAP3K14","ATP1A1","TRERF1","APPL2","PILRB","LGR4","MPZL1","FKBP5","PIK3C2G","SVIL","SYNE2","ATP1B3","TP63","SLC39A11","GRIP1","PRH1","HIP1","FNDC3B","NRG1","GCLC","NUCKS1","LAMC2")
# 提取对应基因的表达数据
expressed_genes <- rownames(GetAssayData(obj, assay = "RNA", slot = "counts"))
genes_of_interest_present <- intersect(genes_of_interest, expressed_genes)


average_expression <- AverageExpression(obj, features = genes_of_interest_present, group.by = "immune_group", return.seurat = TRUE)
mat <- average_expression$RNA@data
# 缩放基因表达到 -1 到 1
scale_to_range <- function(x, new_min = -1, new_max = 1) {
  old_min <- min(x, na.rm = TRUE)
  old_max <- max(x, na.rm = TRUE)
  scaled <- (x - old_min) / (old_max - old_min) * (new_max - new_min) + new_min
  return(scaled)
}

mat <- apply(mat, 1, scale_to_range) # 按行缩放
mat <- t(mat) # 转置回来以匹配原矩阵的结构
head(mat)


# 行注释：标记的基因
highlight_genes <- unique(c("FLNB","KRTDAP",
                            "KRT1", "KRT10","GJB6", "TMEM45A", "EPHA4", "PERP", "EVPL", "CDH1", "TRIM29","STAT3",
                            "KRT6A","KRT6B","KRT16",
                            "LYPD3", "KLK5", "KRT80", "PPARD", "TRPV3", "ERO1A", "ANXA1", "HEPHL1","UPP1",
                            "BNC2", "FOXP1", "TP63","MAP3K14",
                            "FOXN3","LAMC2", "NRG1"))

highlight_indices <- which(rownames(mat) %in% highlight_genes)

row_anno <- rowAnnotation(
  gene_mark = ComplexHeatmap::anno_mark(
    at = highlight_indices,
    labels = rownames(mat)[highlight_indices]
  )
)

# 列注释：CellType
col_anno <- HeatmapAnnotation(
  immune_group = obj@meta.data$immune_group[match(colnames(mat), obj@meta.data$immune_group)],
  col = list(immune_group = c('1','2','3','4','5','6'))
)

# 保存热图为 PDF
pdf(file = "tumor_Heatmap_SIXsubtype_DEG_cluster_columns.pdf", width = 8, height = 12)
# 绘制热图
p <- ComplexHeatmap::Heatmap(
  mat,
  cluster_rows = FALSE,  # 不对行进行聚类
  cluster_columns = TRUE,  # 不对列进行聚类
  col = colorRampPalette(c("#1f78b4", "white", "#FF0000"))(50),#c("#1f78b4", "white", "#FF0000")c("#9400D3", "#FFF8DC", "#FFFF00")
  show_row_names = FALSE,
  show_column_names = TRUE,
  right_annotation = row_anno,  # 使用行注释添加标记
  top_annotation = col_anno
)
print(p)
dev.off()


