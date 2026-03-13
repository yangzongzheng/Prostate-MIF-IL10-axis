library(MuDataSeurat)
library(Seurat)
library(dplyr)
library(ggplot2)
library(tibble)
library(tidyr)

setwd("/data/User/yangzongzheng/project/PCa_public/Results/immune_environment/boxplot/T_score/")
seurat_obj <- ReadH5AD("/data/User/yangzongzheng/project/PCa_public/data/immune_pca_umap.h5ad")
colnames(seurat_obj@meta.data)
unique(seurat_obj@meta.data$cell_type)
# 设置 subtype 因子顺序和对应颜色
cell_subtypes <- c("C0_Early_Myeloid", "C1_pDC_CLEC4C", "C2_Neutro_MPO", "C3_Mono_FCGR3A", "C4_Marco_TNF", "C5_DC_CLEC9A", "C6_DC_CCR7", "C7_Langerhans_CD207", "C8_Marco_ILR2", "C9_Marco_IL1B", "C10_Osteoclasts_ACP5", "Mast",
                   "C0_CD8_CTL_KLRC1", "C1_CD4_Th17_IL17A", "C2_CD4_NaiveT_SELL", "C3_CD8_CTL_KLRG1", "C4_CD8_CTL_GZMK", "C5_CD4_Treg_FOXP3", "NK", 
                   "C0_MatureB_FCRL3", "C1_ILB_GPR183", "C2_ActivatedB_CD69", "C3_PrecursorB_CD19", "C4_PlasmaB_MZB1", "C5_ActivatedB_CD86", "C6_ProgenitorB_CD34")
colors <- c("#ed1299", "#09f9f5", "#246b93", "#cc8e12", "#d561dd", "#c93f00", "#4aef7b", "#e86502", "#8249aa", "#99db27", "#ff523f", "#03827f", 
            "#931635", "#373bbf", "#ef3bb6", "#1a918f", "#ff66fc", "#7149af", "#8e3af4", 
            "#57e559",  "#f9a270", "#db5e92", "#6f25e8", "#0dbc21", "#6373ed", "#d80fc1")
named_colors <- setNames(colors, cell_subtypes)

# 应用顺序到 subtype
score_long$subtype <- factor(score_long$subtype, levels = cell_subtypes)

Idents(seurat_obj) <- 'subtype'
seurat_obj <- subset(seurat_obj, ident = c("C0_CD8_CTL_KLRC1", "C1_CD4_Th17_IL17A", "C2_CD4_NaiveT_SELL", "C3_CD8_CTL_KLRG1", "C4_CD8_CTL_GZMK", "C5_CD4_Treg_FOXP3"))
# 定义基因集
CoStimulatory <- list(c("CD27", "CD28", "CD40LG", "ICOS", "SLAMF1", "TNFRSF14", "TNFRSF18", "TNFRSF4", "TNFRSF9", "ICOSLG", "TNFRSF8", "CD226", "TNFRSF25"))
Cytotoxic <- list(c("GNLY", "GZMA", "GZMB", "GZMK", "IFNG", "NKG7", "PRF1", "CST7", "TNFSF10", "CCL4", "CCL3", "FASLG", "CD44"))
Exhaustion <- list(c("BTLA", "CD276", "CTLA4", "ENTPD1", "HAVCR2", "IDO1", "KLRC1", "LAG3", "LAYN", "LGALS9", "LILRB2", "LILRB4", "CD274", "PDCD1LG2", "TDO2", "TIGIT", "VSIR", "PDCD1", "CXCL13"))
Inhibitory <- list(c("BTLA", "VSIR", "CD160", "CD244", "CD274", "CTLA4", "HAVCR2", "LAG3", "LAIR1", "TIGIT"))

type_list <- c(CoStimulatory, Cytotoxic, Exhaustion, Inhibitory)
names(type_list) <- c('CoStimulatory', 'Cytotoxic', 'Exhaustion', 'Inhibitory')

seurat_obj <- AddModuleScore(seurat_obj,
                            features = CoStimulatory,
                            ctrl = 100,
                            name = paste0("CoStimulatory_score"))

seurat_obj <- AddModuleScore(seurat_obj,
                            features = Cytotoxic,
                            ctrl = 100,
                            name = paste0("Cytotoxic_score"))

seurat_obj <- AddModuleScore(seurat_obj,
                            features = Exhaustion,
                            ctrl = 100,
                            name = paste0("Exhaustion_score"))

seurat_obj <- AddModuleScore(seurat_obj,
                            features = Inhibitory,
                            ctrl = 100,
                            name = paste0("Inhibitory_score"))

colnames(seurat_obj@meta.data)[which(colnames(seurat_obj@meta.data) == "CoStimulatory_score1")] <- "CoStimulatory"
colnames(seurat_obj@meta.data)[which(colnames(seurat_obj@meta.data) == "Cytotoxic_score1")] <- "Cytotoxic"
colnames(seurat_obj@meta.data)[which(colnames(seurat_obj@meta.data) == "Exhaustion_score1")] <- "Exhaustion"
colnames(seurat_obj@meta.data)[which(colnames(seurat_obj@meta.data) == "Inhibitory_score1")] <- "Inhibitory"
# 汇总每个 sample 的平均分
score_df <- seurat_obj@meta.data %>%
  select(sample, subtype, CoStimulatory, Cytotoxic, Exhaustion, Inhibitory) %>%
  group_by(sample, subtype) %>%
  summarise(across(c(CoStimulatory, Cytotoxic, Exhaustion, Inhibitory), mean, na.rm = TRUE), .groups = "drop")

# 转为长表格式
score_long <- pivot_longer(score_df,
                           cols = c('CoStimulatory', 'Cytotoxic', 'Exhaustion', 'Inhibitory'),
                           names_to = "Score_Type",
                           values_to = "Score_Value")

# 设置 subtype 为因子并排序
score_long$subtype <- factor(score_long$subtype, levels = cell_subtypes)

# 绘图：每个得分类型一个 PDF
for (score in unique(score_long$Score_Type)) {
  plot_df <- score_long %>% filter(Score_Type == score)
  
  pdf(paste0(score, "_subtype_boxplot.pdf"), width = 5, height = 5)
  p <- ggplot(plot_df, aes(x = subtype, y = Score_Value, fill = subtype)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.8, color = "black") +
    geom_jitter(aes(group = sample), shape = 21, size = 1, color = "black", width = 0.2, alpha = 0.8) +
    scale_fill_manual(values = named_colors) +
    labs(title = paste0(score, " score by subtype"),
         x = "Subtype", y = paste0(score, " score")) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none")
  print(p)
  dev.off()
}

# 统计学检验：每个得分类型做 subtype 间比较
all_pvals <- lapply(unique(score_long$Score_Type), function(score) {
  df <- score_long %>% filter(Score_Type == score)
  p <- pairwise.wilcox.test(df$Score_Value, df$subtype, p.adjust.method = "BH")
  as.data.frame(as.table(p$p.value)) %>%
    setNames(c("group1", "group2", "p_value")) %>%
    mutate(score_type = score)
}) %>% bind_rows()

# 保存检验结果
write.csv(all_pvals, "subtype_score_pairwise_pvalues.csv", row.names = FALSE)