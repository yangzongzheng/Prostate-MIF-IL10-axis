library(reshape)
library(reshape2)
library(tidyverse)
library(dplyr)
setwd('/data/User/yangzongzheng/project/PCa_public/Results/immune_environment/GO/source/')

#### to extract the Pvalue and genes in each pathway of all GMs
enrichment_all <-read.csv("GO_AllLists.csv")
enrichment_all$names <- paste0(enrichment_all$Category, "_",enrichment_all$GO, "_", enrichment_all$Description)

enrichment_all_dcast <- dcast(enrichment_all, names ~ GeneList, value.var = "LogP", fill = 0)
enrichment_all_dcast <- column_to_rownames(enrichment_all_dcast, var = "names")

enrichment_all_dcast$sigPvalue_min <- apply(enrichment_all_dcast, 1, min)
enrichment_all_dcast$sigPvalue_median <- apply(enrichment_all_dcast, 1, median)
enrichment_all_dcast$sigPvalue_mean <- apply(enrichment_all_dcast, 1, mean)
enrichment_all_dcast$sigPvalue_diff <- enrichment_all_dcast$sigPvalue_mean - enrichment_all_dcast$sigPvalue_min

enrichment_all_Hits <- dcast(enrichment_all, names ~ GeneList, value.var = "Hits", fill = 0)
enrichment_all_Hits <- column_to_rownames(enrichment_all_Hits, var = "names")
enrichment_all_Hits <- enrichment_all_Hits[rownames(enrichment_all_dcast),]

enrichment_all_dcast_combin <- cbind(enrichment_all_dcast, enrichment_all_Hits[rownames(enrichment_all_dcast),])
enrichment_all_dcast_combin$category <- sapply(rownames(enrichment_all_dcast_combin), function(x) unlist(strsplit(x,"_", fixed = TRUE))[1])
enrichment_all_dcast_combin$GO <- sapply(rownames(enrichment_all_dcast_combin), function(x) unlist(strsplit(x,"_", fixed = TRUE))[2])
enrichment_all_dcast_combin$Description <- sapply(rownames(enrichment_all_dcast_combin), function(x) unlist(strsplit(x,"_", fixed = TRUE))[3])

write.csv(enrichment_all_dcast_combin, "GO_AllLists_dcast.csv")

### select pathways
search_strings <- c("GO:0042113_B cell activation","GO:0050855_regulation of B cell receptor signaling pathway","GO:0050678_regulation of epithelial cell proliferation","M5930_HALLMARK EPITHELIAL MESENCHYMAL TRANSITION",
                    "GO:0050839_cell adhesion molecule binding","GO:0001525_angiogenesis","hsa04148_Efferocytosis","R-HSA-198933_Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell",
                    "GO:1903555_regulation of tumor necrosis factor superfamily cytokine production","GO:0006954_inflammatory response","GO:2000147_positive regulation of cell motility","GO:0032649_regulation of type II interferon production",
                    "GO:0002685_regulation of leukocyte migration","R-HSA-6798695_Neutrophil degranulation","GO:0002274_myeloid leukocyte activation","GO:0050729_positive regulation of inflammatory response",
                    "hsa04613_Neutrophil extracellular trap formation","GO:0002252_immune effector process","GO:0002697_regulation of immune effector process","GO:0071345_cellular response to cytokine stimulus")
matching_rows <- sapply(search_strings, function(x) grepl(x, rownames(enrichment_all_dcast_combin)))

# 将结果矩阵转换为逻辑向量
matching_rows <- rowSums(matching_rows) > 0
filtered_data <- enrichment_all_dcast_combin[matching_rows, ]
print(filtered_data)
nrow(filtered_data)

## to plot the bubble plots
enrichment_all_filt <- enrichment_all[enrichment_all$GO%in%filtered_data$GO,]
matching_rows <- sapply(search_strings, function(x) grepl(x, enrichment_all_filt$names))
matching_rows <- rowSums(matching_rows) > 0
enrichment_all_filt <- enrichment_all_filt[matching_rows, ]
nrow(enrichment_all_filt)
# enrichment_all_filt <- mutate(enrichment_all_filt, GeneList = case_when(GeneList=="Acinar_Cell_region" ~ "ACR",
#                                                                        GeneList== "ADM_region_1" ~ "ADR1",GeneList=="ADM_region_2" ~ "ADR2",
#                                                                        GeneList== "ADM_region_3" ~ "ADR3",GeneList=="ADM_region_4" ~ "ADR4",
#                                                                        GeneList=="Immune_Cell_region"~"ICR",
#                                                                        GeneList=="Mesenchymal_Cell_region_1" ~ "MCR1",GeneList=="Mesenchymal_Cell_region_2" ~ "MCR2",
#                                                                        GeneList=="Mesenchymal_Cell_region_3" ~ "MCR3",
#                                                                        GeneList=="Tumor_around_region_1"~"TAR1",GeneList=="Tumor_around_region_2"~"TAR2",
#                                                                        GeneList=="Tumor_around_region_3"~"TAR3",GeneList=="Tumor_around_region_4"~"TAR4",
#                                                                        GeneList=="Tumor_around_region_5"~"TAR5",
#                                                                        GeneList=="Tumor_Cell_region_1"~"TCR1",GeneList=="Tumor_Cell_region_2"~"TCR2",
#                                                                        GeneList=="Tumor_Cell_region_3"~"TCR3",GeneList=="Tumor_Cell_region_4"~"TCR4"))
enrichment_all_filt$LogP <- -enrichment_all_filt$LogP
enrichment_all_filt$LogP[enrichment_all_filt$LogP > 10] <- 10
# enrichment_all_filt$Enrichment <- log(enrichment_all_filt$Enrichment)
# enrichment_all_filt$Log.q.value. <- log(-enrichment_all_filt$Log.q.value.)
enrichment_all_filt$Description <- gsub("HALLMARK ", "", enrichment_all_filt$Description, fixed = TRUE)
enrichment_all_filt$Description <- str_to_title(enrichment_all_filt$Description)

# enrichment_all_filt[enrichment_all_filt$Description=='Signaling By Tgf-Beta Receptor Complex','Description'] = 'TGF-beta Receptor Complex Signaling'
# enrichment_all_filt[enrichment_all_filt$Description=='Ppar Signaling','Description'] = 'PPAR Signaling'
# enrichment_all_filt[enrichment_all_filt$Description=='Regulation Of Cellular Response To Stress','Description'] = 'Cellular Response To Stress'
# enrichment_all_filt[enrichment_all_filt$Description=='Regulation Of Cell Projection Organization','Description'] = 'Cell Projection Organization'
# enrichment_all_filt[enrichment_all_filt$Description=='Myc Targets V1','Description'] = 'MYC Targets V1'
# enrichment_all_filt[enrichment_all_filt$Description=='Antigen Processing And Presentation Of Endogenous Antigen','Description'] = 'Antigen Processing'
# enrichment_all_filt[enrichment_all_filt$Description=='Regulation Of Supramolecular Fiber Organization','Description'] = 'Supramolecular Fiber Organization'

# enrichment_all_filt <- filter(enrichment_all_filt, enrichment_all_filt$Description != 'Plasma Membrane Bounded Cell Projection Morphogenesis')
# enrichment_all_filt <- filter(enrichment_all_filt, enrichment_all_filt$Description != 'Prion Disease')
# enrichment_all_filt <- filter(enrichment_all_filt, enrichment_all_filt$Description != 'Aerobic Respiration')
# enrichment_all_filt <- filter(enrichment_all_filt, enrichment_all_filt$Description != 'Network Map Of Sars Cov 2 Signaling Pathway')

new_order <- c("Regulation Of B Cell Receptor Signaling Pathway", "B Cell Activation", "Regulation Of Immune Effector Process", "Immune Effector Process", "Cellular Response To Cytokine Stimulus", "Neutrophil Degranulation",
               "Inflammatory Response", "Regulation Of Tumor Necrosis Factor Superfamily Cytokine Production", "Immunoregulatory Interactions Between A Lymphoid And A Non-Lymphoid Cell", "Positive Regulation Of Inflammatory Response", 
               "Myeloid Leukocyte Activation", "Neutrophil Extracellular Trap Formation", "Epithelial Mesenchymal Transition", "Positive Regulation Of Cell Motility", "Efferocytosis", "Angiogenesis", "Cell Adhesion Molecule Binding",
               "Regulation Of Leukocyte Migration", "Regulation Of Type Ii Interferon Production", "Regulation Of Epithelial Cell Proliferation")

new_order <- rev(new_order)
enrichment_all_filt$Description <- factor(enrichment_all_filt$Description, levels = new_order)
print(enrichment_all_filt)
unique(enrichment_all_filt$Description)
nrow(enrichment_all_filt)
# 手动设置 GeneList 顺序
custom_order <- c('BBM','DBM','IBM','BMT','Tumor','Adjacent','Normal')  # 自定义顺序
# 设置顺序
enrichment_all_filt$GeneList <- factor(enrichment_all_filt$GeneList, levels = custom_order)
pdf("GO_AllLists_filter_bubble.pdf", width = 13, height = 8)
ggplot(enrichment_all_filt, aes(GeneList, Description)) +
  geom_point(aes(fill = LogP, size = Enrichment), alpha = 0.9, pch = 21, colour = "gray25") +
  scale_fill_gradient(low = '#3288bd', high = 'firebrick3') + 
  scale_size_continuous(range = c(1, 10)) + 
  labs(y = '', x = '', fill = '-log10pvalue', size = 'Enrichment') + 
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        axis.text = element_text(colour = "#000000", size = 17))
dev.off()