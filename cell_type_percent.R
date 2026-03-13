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
workdir <- "/hsfscqjf1/ST_CQ/P23Z28400N0255/yangzongzheng/PCa_public/Results/UMAP/subtype/immune_environment/figure/"
setwd(workdir)

obj1 <- ReadH5AD('/hsfscqjf1/ST_CQ/P23Z28400N0255/zhangqian/prjPhD_PCA/result/1.2_merge/subtype/B_Plasma_umap.h5ad')
obj2 <- ReadH5AD('/hsfscqjf1/ST_CQ/P23Z28400N0255/zhangqian/prjPhD_PCA/result/1.2_merge/subtype/T_NK_umap.h5ad')
obj3 <- ReadH5AD('/hsfscqjf1/ST_CQ/P23Z28400N0255/zhangqian/prjPhD_PCA/result/1.2_merge/subtype/Myeloid_umap.h5ad')

obj1@meta.data$immune_type <- obj1@meta.data$Bcell_type
obj2@meta.data$immune_type <- obj2@meta.data$T_cell_type
obj3@meta.data$immune_type <- obj3@meta.data$Myeloid_type

obj1@meta.data$Bcell_type <- NULL
obj2@meta.data$T_cell_type <- NULL
obj3@meta.data$Myeloid_type <- NULL

# 合并单细胞数据
obj <- merge(x = obj1, y = list(obj2, obj3))

levels_B <- c(  "C0_MemeryB_HSPs", "C1_ActiveB_CD69_Lo", "C2_ActiveB_CD69_Hi", "C3_ImmatureB_1",
  "C4_ImmatureB_2", "C5_ImmatureB_3", "C6_PlasmaB_1", "C7_PlasmaB_2", "C8_PlasmaB_3",
  "C9_PlasmaB_4", "C10_PlasmaB_5", "C11_PlasmaB_6")

levels_T <- c('C0_CD4_Treg', 'C1_CD4_Trm', 'C2_CD4_Th17',  
    'C3_CD4_Naive', 'C4_CD8_CTL_KLRG1', 'C5_CD8_CTL_GZMK',  
    'C6_CD8_CTL_KLRC1', 'C7_CD8_CTL_IFNG', 'C8_CD8_Active_HSPs',  
    'C9_CD8_CTL_KLRB1', 'NK')
levels_Myeloid <- c(
  "C0_MPPs", "C1_GMPs", "C2_pDC", "C3_DC_1", "C4_DC_2", "C5_DC_3", 
  "C6_Marco_SPP1", "C7_Marco_CXCL9", "C8_Marco_SEPP1", "C9_Marco_TNF", 
  "C10_Marco_CXCL8", "C11_Marco_other", "C12_Neutro", "C13_CD14_Mono_1", 
  "C14_CD14_Mono_2", "C15_CD14_Mono_3", "C16_CD14_Mono_4", "C17_CD14_Mono_5", 
  "C18_CD14_Mono_6", "C19_CD14_Mono_7", "C20_CD14_Mono_8", "C21_CD16_Mono_1", 
  "C22_CD16_Mono_2"
)
obj@meta.data$cell_type = factor(obj@meta.data$cell_type,levels =levels)
seurat_meta2 <- obj@meta.data %>% tibble::rownames_to_column('cell_id')  #将输入数据框的行名转换为一个新的列,列名为 'cell_id'
meta_subset = seurat_meta2[,c('cell_id','orig.ident', 'cell_type')] %>%
  mutate(id = paste0(orig.ident, cell_type)) %>%
  group_by(orig.ident) %>% #按 'orig.ident' 列对数据进行分组
  mutate('num_orig.ident'=length(cell_id)) %>% #每个分组(即每个 'orig.ident')中 'cell_id' 列的长度 
  ungroup() %>% #取消之前的分组,让后续操作应用于整个数据框
  group_by(id) %>%
  mutate('num_id'=length(cell_id)) %>% #每个细胞类型中的细胞数量
  ungroup() %>%
  mutate('pct'=num_id/num_orig.ident)

meta_subset2 = meta_subset %>% select(orig.ident, pct, cell_type) %>% distinct() #distinct()去除重复的行
colors = c("#ed1299",  "#246b93", "#cc8e12", "#9ed84e", "#c93f00", "#ddd53e", 
            "#e86502", "#d561dd", "#39ba30", "#280f7a")
pdf('figure_cellProportion.pdf', width=8, height=4, onefile = F)
ggplot(meta_subset2, aes(x = orig.ident, y = pct)) +
  geom_bar(aes(fill=cell_type), position='stack', stat = 'identity') +
  theme(panel.background = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1,, size = 12, face = "bold"),
        axis.text.y = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 12, face = "bold"), #图例字体变粗
        strip.background = element_rect(fill = 'transparent', colour = 'black', size = 1, linetype = 'solid'))+
  scale_fill_manual(values = colors ) +
  guides(fill=guide_legend(title='Cell type'), title.theme = element_text(size = 12, face = "bold")) +
  labs(x='Patient ID', y='Cell proportions')  +
  scale_y_continuous(expand = c(0,.009), limits=c(0,1))
dev.off()
table(obj@meta.data$orig.ident)
