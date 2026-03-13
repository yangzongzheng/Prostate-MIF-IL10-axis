library(Seurat)
library(CellChat)
library(MuDataSeurat)
library(future)
library(dplyr)

workdir <- "/data/User/yangzongzheng/project/PCa_public/Results/immune_environment/cellchat/immune_group/"
setwd(workdir)

# 读取数据
obj <- ReadH5AD('/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5ad')

# 确保 immune_group 是 factor
obj$immune_group <- as.factor(as.character(obj$immune_group))
obj$immune_group <- droplevels(obj$immune_group)

table(obj$immune_group)

# Normalize（全体一起）
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)     
#-----------------------------
# 创建 CellChat 对象（重点）
#-----------------------------
obj_cellchat <- createCellChat(object = obj@assays$RNA@data)

meta <- data.frame(
  group = obj$immune_group,
  row.names = names(obj$immune_group)
)

obj_cellchat <- addMeta(obj_cellchat, meta = meta, meta.name = "immune_group")
obj_cellchat <- setIdent(obj_cellchat, ident.use = "immune_group")

groupSize <- as.numeric(table(obj_cellchat@idents))
print(groupSize)

#-----------------------------
# 加载数据库
#-----------------------------
CellChatDB <- CellChatDB.human
obj_cellchat@DB <- CellChatDB

showDatabaseCategory(CellChatDB)

#-----------------------------
# 数据预处理
#-----------------------------
obj_cellchat <- subsetData(obj_cellchat)
obj_cellchat@data.raw <- obj_cellchat@data

#-----------------------------
# 解决 ifelse 内存问题（保留你原来的方案）
#-----------------------------
my_ifelse <- function(test, yes, no) {
  if (is.function(yes) || is.function(no)) {
    if (test) yes else no
  } else {
    base::ifelse(test, yes, no)
  }
}

identifyOverExpressedInteractions_mod <- identifyOverExpressedInteractions
new_env <- new.env(parent = environment(identifyOverExpressedInteractions))
assign("ifelse", my_ifelse, envir = new_env)
environment(identifyOverExpressedInteractions_mod) <- new_env

#-----------------------------
# 计算 overexpressed
#-----------------------------
obj_cellchat <- identifyOverExpressedGenes(obj_cellchat)
obj_cellchat <- identifyOverExpressedInteractions_mod(obj_cellchat)

#-----------------------------
# 计算通讯概率（核心）
#-----------------------------
obj_cellchat@idents <- droplevels(obj_cellchat@idents)

obj_cellchat <- computeCommunProb(obj_cellchat)
obj_cellchat <- filterCommunication(obj_cellchat, min.cells = 10)

obj_cellchat <- computeCommunProbPathway(obj_cellchat)
obj_cellchat <- aggregateNet(obj_cellchat)
obj_cellchat <- netAnalysis_computeCentrality(obj_cellchat, slot.name = "netP")

#-----------------------------
# 保存结果
#-----------------------------
saveRDS(obj_cellchat, "ImmuneGroup_CellChat_all_samples.rds")
