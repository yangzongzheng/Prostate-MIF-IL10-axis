library(tidyverse)
library(Seurat)
library(MuDataSeurat)
library(SeuratDisk)
library(ggplot2)
library(cowplot)
library(dplyr)
library(rstatix)

obj <- ReadH5AD('/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5ad')

setwd('/data/User/yangzongzheng/project/PCa_public/Results/celltype/PCA/gene_violin/')

str(obj)
# # 定义颜色映射
source_order <- c('BBM','DBM','IBM','BMT','Tumor','Adjacent','Normal')
obj@meta.data$Source <- factor(obj@meta.data$Source, levels = source_order)
colors <- c('#bbd1e7','#99b9e9','#85a2d2','#c2acda','#e3716e','#e9b6be','#fdf5f1')
named_colors <- setNames(colors, source_order)
cell_subtypes <- c("C0_Early_Myeloid", "C1_pDC_CLEC4C", "C2_Neutro_MPO", "C3_Mono_FCGR3A", "C4_Marco_TNF", "C5_DC_CLEC9A", "C6_DC_CCR7", "C7_Langerhans_CD207", "C8_Marco_ILR2", "C9_Marco_IL1B", "C10_Osteoclasts_ACP5", "Mast",
                   "C0_CD8_CTL_KLRC1", "C1_CD4_Th17_IL17A", "C2_CD4_NaiveT_SELL", "C3_CD8_CTL_KLRG1", "C4_CD8_CTL_GZMK", "C5_CD4_Treg_FOXP3", "NK", 
                   "C0_MatureB_FCRL3", "C1_ILB_GPR183", "C2_ActivatedB_CD69", "C3_PrecursorB_CD19", "C4_PlasmaB_MZB1", "C5_ActivatedB_CD86", "C6_ProgenitorB_CD34")
obj@meta.data$subtype <- factor(obj@meta.data$subtype, levels = cell_subtypes) 
colors <- c("#ed1299", "#09f9f5", "#246b93", "#cc8e12", "#d561dd", "#c93f00", "#4aef7b", "#e86502", "#8249aa", "#99db27", "#ff523f", "#03827f", 
            "#931635", "#373bbf", "#ef3bb6", "#1a918f", "#ff66fc", "#7149af", "#8e3af4", 
            "#57e559",  "#f9a270", "#db5e92", "#6f25e8", "#0dbc21", "#6373ed", "#d80fc1")
named_colors <- setNames(colors, cell_subtypes)
# group <- c('1', '2', '3', '4', '5', '6')
# obj@meta.data$immune_group <- factor(obj@meta.data$immune_group, levels = group) 
# color2 <- c('#E3716E', '#ECA680', '#7AC7E2', '#F7DF87', '#54BEAA', '#BDB5E1')
# group_colors <- setNames(color2, group)

Idents(obj) <- 'cell_type'
obj <- subset(obj, ident = c("B/Plasma"))
# 选择感兴趣的基因
genes_of_interest <- c("CD74", "CXCR4")

# 提取表达数据
pca_data <- FetchData(obj, vars = genes_of_interest)

# 将表达数据整理成长格式，并添加 Source 信息
pca_long <- pca_data %>%
  mutate(subtype = obj@meta.data$subtype) %>%
  pivot_longer(cols = genes_of_interest, names_to = "Feat", values_to = "Expr")
  # 设置基因顺序
pca_long$Feat <- factor(pca_long$Feat, levels = genes_of_interest)

# 绘制堆叠小提琴图
pdf('cd73_cxcr4violin.pdf', width = 4, height = 5)
p <- ggplot(pca_long, aes(subtype, Expr, fill = subtype)) +  # 基础映射，横轴为fib_type
  geom_violin(scale = "width", adjust = 1, trim = TRUE) +  # 小提琴图
  
  # y轴设置 - 去除刻度，仅在最后一两个刻度位置显示刻度标签
  scale_y_continuous(expand = c(0, 0),
                     labels = function(x) c(rep("", times = length(x) - 1), "")) +
  
  # 分面设置 - 按基因进行分面，纵轴共用，但不显示刻度
  facet_grid(rows = vars(Feat), scales = "free", switch = "y") +
  
  # 自定义填充颜色
  scale_fill_manual(values = named_colors) +
  
  # 使用 cowplot 主题
  theme_cowplot(font_size = 12) +
  
  # 自定义主题，尤其是分面和轴的样式
  theme(legend.position = "none",  # 不显示图例
        panel.spacing = unit(0, "lines"),  # 面板间距
        plot.title = element_text(hjust = 0.5),  # 标题居中
        panel.background = element_rect(fill = NA, color = "black"),  # 面板背景色
        strip.background = element_blank(),  # 去掉分面标题背景
        strip.text = element_text(face = "bold"),  # 分面标题加粗
        strip.text.y.left = element_text(angle = 0),  # 左侧分面标签水平显示
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 8),  # x轴标签旋转30度
        axis.title.y = element_blank(),  # 去除y轴标题
        axis.text.y = element_blank(),  # 去除y轴刻度标签
        axis.ticks.y = element_blank()) +  # 去除y轴刻度线
  
  # 设置x轴标题和y轴基因名称
  xlab("Source") +  # x轴为fib_type
  ylab("")  # y轴为空，y轴位置仅显示分面标题
print(p)
dev.off()

# 设置分组列，只需修改这一处即可改变分组依据
group_column <- "Source"  # 比如换成 "condition"

# 提取每个样本的基因表达数据
expression_matrix <- GetAssayData(obj, assay = "RNA", slot = "data")[genes_of_interest, ]
meta_data <- obj@meta.data[, c("sample", group_column)]
colnames(meta_data)[2] <- "Group"  # 标准化列名，便于后续处理

# 转换表达矩阵并合并元数据
expression_data <- as.data.frame(t(as.matrix(expression_matrix)))
expression_data <- cbind(expression_data, meta_data)

# 计算每个样本的平均表达值
sample_means <- expression_data %>%
  group_by(sample, Group) %>%
  summarise(across(all_of(genes_of_interest), mean), .groups = "drop")

# 构造组别对
source_groups <- unique(sample_means$Group)
group_pairs <- combn(source_groups, 2, simplify = FALSE) %>% 
  map_dfr(~ data.frame(Group1 = .[1], Group2 = .[2]))

# 初始化结果表
results <- expand_grid(
  Gene = genes_of_interest,
  group_pairs
) %>% 
  mutate(p.value = NA_real_, padj = NA_real_)

# 循环计算组间差异
for (i in seq_len(nrow(results))) {
  gene <- results$Gene[i]
  group1 <- results$Group1[i]
  group2 <- results$Group2[i]
  
  data_subset <- sample_means %>%
    filter(Group %in% c(group1, group2)) %>%
    select(Group, all_of(gene)) %>% 
    rename(Expression = all_of(gene))
  
  if (n_distinct(data_subset$Group) < 2) next
  
  test_result <- wilcox.test(Expression ~ Group, data = data_subset)
  results$p.value[i] <- test_result$p.value
}

# 多重检验校正
results <- results %>%
  group_by(Gene) %>%
  mutate(padj = p.adjust(p.value, method = "BH")) %>%
  ungroup()

# 保存结果
write.csv(results, "checkpoint_pairwise_padj.csv", row.names = FALSE)
