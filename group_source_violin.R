library(MuDataSeurat)
library(dplyr)
library(ggplot2)
library(scales)      
library(tidyverse)
library(Seurat)
library(broom)
setwd("/data/User/yangzongzheng/project/PCa_public/Results/immune_environment/percent/")
obj <- ReadH5AD("/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5ad")
obj@meta.data <- obj@meta.data[, !duplicated(colnames(obj@meta.data))]
unique(obj@meta.data$subtype)
colnames(obj@meta.data)
source_order <- c('BBM','DBM','IBM','BMT','Tumor','Adjacent','Normal')
obj@meta.data$Source <- factor(obj@meta.data$Source, levels = source_order) 
colors <- c('#bbd1e7','#99b9e9','#85a2d2','#c2acda','#e3716e','#e9b6be','#fdf5f1')

# 1. 先把 immune_group 的各个类别取出来，生成与 colors 对应的命名向量
group <- unique(obj@meta.data$immune_group)
group <- sort(group)  # 如果需要按字母或数值顺序
group_colors <- setNames(colors, group)

# 3. 计算各 sample 中，每个 immune_group 的细胞比例
df <- obj@meta.data %>%
  as.data.frame() %>%
  select(Source, sample, immune_group) %>%
  mutate(
    Source       = factor(Source, levels = source_order),
    sample       = factor(sample),
    immune_group = factor(immune_group, levels = group)
  )

# 先算每个 sample 总细胞数
df_total <- df %>%
  group_by(Source, sample) %>%
  summarise(n_total = n(), .groups = 'drop')

# 再算每个 immune_group-样本-来源 的数量
df_grp <- df %>%
  group_by(Source, sample, immune_group) %>%
  summarise(n_grp = n(), .groups = 'drop')

# 合并并计算百分比
df_pct <- df_grp %>%
  left_join(df_total, by = c("Source","sample")) %>%
  mutate(pct = n_grp / n_total * 100)

# 4. 绘图并输出到 PDF
pdf("source_group_violin.pdf", width = 6, height = 6)

ggplot(df_pct, aes(x = Source, y = pct, fill = Source)) +
  geom_boxplot(outlier.shape = 21, outlier.size = 2, alpha = 0.8, color = "black") +
  # jitter 展示每个 sample 的点：shape=21 带填充值的点，color="black" 为边框
  geom_jitter(aes(fill = Source), shape = 21, size = 1.5, color  = "black", width  = 0.2, alpha  = 0.7  ) +
  facet_wrap(~ immune_group, ncol = 2, scales = "free_y") +
  scale_fill_manual(name = "Source", values = setNames(colors, source_order)) +
  labs(x = "Source", y = "Cell proportion (%) per sample", title = "各免疫组在不同 Source 中的样本内百分比分布" ) +
  theme_bw() +
  theme(
    # 去掉所有网格线
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    
    legend.position   = "none",
    axis.text.x       = element_text(angle = 45, hjust = 1),
    strip.text        = element_text(size = 10)
  )

dev.off()
library(dplyr)
pvals_df <- df_pct %>% group_by(immune_group) %>% do(
  as.data.frame(as.table(pairwise.wilcox.test(.$pct, .$Source, p.adjust.method = "BH")$p.value)) %>%
    setNames(c("group1","group2","p_value"))
)
write.csv(pvals_df, "source_group_pairwise_pvalues.csv", row.names = FALSE)
