library(dplyr)
library(Seurat)
library(patchwork)
library(monocle)
library(MuDataSeurat)
library(RColorBrewer)
library(pheatmap)
library(future)

# 设置 future 参数，加速计算（根据实际核数调整workers）
options(future.globals.maxSize = 50 * 1024^3)        # 提升到 6 GiB :contentReference[oaicite:7]{index=7}
# --- 启动并行 ---
future::plan(multisession, workers = 3)    

workdir <- "/data/User/yangzongzheng/project/PCa_public/Results/immune_environment/monocle2/Myeloid2/"
setwd(workdir)
seurat_comb_singlet <- ReadH5AD('/data/User/yangzongzheng/project/PCa_public/data/Myeloid_all_umap.h5ad')
Idents(seurat_comb_singlet) <- 'subtype'
subtypes <- c("C0_Early_Myeloid", "C3_Mono_FCGR3A", "C4_Marco_TNF", "C8_Marco_ILR2", "C9_Marco_IL1B")
### c("C0_Early_Myeloid", "C1_pDC_CLEC4C", "C2_Neutro_MPO", "C3_Mono_FCGR3A", "C4_Marco_TNF", "C5_DC_CLEC9A", "C6_DC_CCR7", "C7_Langerhans_CD207", "C8_Marco_ILR2", "C9_Marco_IL1B", "C10_Osteoclasts_ACP5")
#line1:0->5,6,7
#line2:0->3 , 3->4,8,9 / 3->10
#line3:0->2
seurat_comb_singlet <- subset(seurat_comb_singlet, ident = subtypes)
seurat_comb_singlet$subtype <- as.factor(as.character(seurat_comb_singlet$subtype))


set.seed(123)
cell_counts <- table(Idents(seurat_comb_singlet))
sample_sizes <- round(10000 * prop.table(cell_counts))
sample_sizes[which.max(sample_sizes)] <- sample_sizes[which.max(sample_sizes)] + (10000 - sum(sample_sizes))

sampled_cells <- unlist(lapply(names(sample_sizes), function(st) {
  sample(WhichCells(seurat_comb_singlet, idents = st), sample_sizes[st])
}))

seurat_comb_singlet <- subset(seurat_comb_singlet, cells = sampled_cells)


expr_matrix <- as(as.matrix(seurat_comb_singlet@assays$RNA@counts),"sparseMatrix")
p_data <- seurat_comb_singlet@meta.data
p_data <- p_data[, 1:(ncol(p_data)-3)]
f_data <- data.frame(gene_short_name=row.names(seurat_comb_singlet), row.names = row.names(seurat_comb_singlet))

pd <- new("AnnotatedDataFrame", data= p_data)
fd <- new("AnnotatedDataFrame", data= f_data)
cds <- newCellDataSet(expr_matrix,
                      phenoData = pd,
                      featureData = fd,
                      lowerDetectionLimit = 0.5,
                      expressionFamily = negbinomial.size())
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)
cds <- detectGenes(cds, min_expr=0.1)
print(head(fData(cds)))
#expressed_genes <- row.names(subset(fData(cds),
                                    #num_cells_expressed >= 10))
#print(expressed_genes)
save(cds, file = "cds.RData")

# expressed_genes <- VariableFeatures(seurat_comb_singlet)
# cds <- setOrderingFilter(cds, expressed_genes)
# pdf(paste0(workdir,"ordering_genes.pdf"))
# plot_ordering_genes(cds)
# dev.off()


deg.cluster <- FindAllMarkers(seurat_comb_singlet)
expressed_genes <- subset(deg.cluster, p_val_adj<0.05)$gene
cds <- setOrderingFilter(cds, expressed_genes)
save(cds, file = "cds_OF.RData")

diff <- differentialGeneTest(cds[expressed_genes,], fullModelFormulaStr="~subtype", core=1)
deg <- subset(diff, qval<0.01)
deg <- deg[order(deg$qval,decreasing = F),]
write.table(deg, file="train.cluster.DEG.xls",col.names=T,row.names=F,sep="\t",quote=F)
deg <- read.table(file="train.cluster.DEG.xls", header = TRUE)
# # print(deg)
ordergene <- deg$gene_short_name

cds <- setOrderingFilter(cds, ordergene)
cds <- reduceDimension(cds, max_components=2, method="DDRTree")
save(cds, file = "cds_RD.RData")

cds <- orderCells(cds) #  root_state = 1
table(pData(cds)$subtype, cds$State)
save(cds, file = "cds_order.RData")

load("cds_order.RData")

pdf(paste0(workdir,"monocle_pseudotime.pdf"),width=4,height=4)
plot_cell_trajectory(cds, color_by="Pseudotime", cell_size=0.3, show_backbone=TRUE)
dev.off()
pdf(paste0(workdir,"monocle_celltype.pdf"),width=5.7,height=5.5)
my_colors <- c("#ed1299", "#cc8e12", "#d561dd", "#8249aa", "#99db27")
##line1  c("#ed1299", "#c93f00", "#4aef7b", "#e86502")
##line2  c("#ed1299", "#cc8e12", "#d561dd", "#8249aa", "#99db27", "#ff523f")
##line3  c("#ed1299", "#246b93")
p <- plot_cell_trajectory(cds, color_by="subtype", cell_size=0.3, show_backbone=TRUE, cell_name_size=1, cell_link_size=0.5) 
p +  scale_color_manual(values = my_colors) +
     theme(legend.text = element_text(size = 6), 
           legend.title = element_text(size = 8))
dev.off()
colors <- c('#bbd1e7','#99b9e9','#85a2d2','#c2acda','#e3716e','#e9b6be','#fdf5f1')
source_order <- c('BBM','DBM','IBM','BMT','Tumor','Adjacent','Normal')
source_colors <- setNames(colors, source_order)
pdf(paste0(workdir,"monocle_source.pdf"),width=4,height=4)
p <- plot_cell_trajectory(cds, color_by="Source", cell_size=0.3, show_backbone=TRUE) 
p +  scale_color_manual(name = "Source", values = source_colors)
dev.off()
