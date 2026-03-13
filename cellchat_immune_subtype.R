library(Seurat)
library(ggsignif)
library(ggpubr)
library(cowplot)
library(dplyr)
library(ggalluvial)
library(CellChat)
library(pheatmap)
library(MuDataSeurat)
library(patchwork)
library(future)
library(parallelly)
library(presto)

workdir <- "/data/User/yangzongzheng/project/PCa_public/Results/immune_environment/cellchat/subtype/"
setwd(workdir)

obj <- ReadH5AD('/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5ad')

# 计算交叉表
cell_count_table <- table(obj@meta.data$immune_group, obj@meta.data$Source)

# 转换为数据框格式（可选）
cell_count_df <- as.data.frame.matrix(cell_count_table)

# 查看表格
print(cell_count_df)

# 如果需要导出到 CSV 文件
write.csv(cell_count_df, "cell_count_table.csv", row.names = TRUE)

dim(obj)
str(obj)
colnames(obj@meta.data)
unique(obj$subtype)
table(obj$Source)
table(obj$subtype)

# --- 调高 future.globals.maxSize 到 6 GiB ---
oMaxSize <- getOption("future.globals.maxSize")     # 记录原值
options(future.globals.maxSize = 50 * 1024^3)        # 提升到 6 GiB :contentReference[oaicite:7]{index=7}

# --- 启动并行 ---
future::plan(multisession, workers = 3)             # 或你需要的 worker 数

#############################创建cellchat对象
for (Source in unique(obj$Source)) {  
    obj_subset <- obj[,obj$Source == Source]
    obj_subset$subtype <- as.factor(as.character(obj_subset$subtype))
    obj_subset$subtype <- droplevels(obj_subset$subtype)
    obj_subset <- NormalizeData(obj_subset, normalization.method = "LogNormalize", scale.factor = 10000)

    obj_cellchat <- createCellChat(obj_subset@assays$RNA@data)  
    obj_meta <- data.frame(group = obj_subset$subtype, row.names = names(obj_subset$subtype))

    obj_cellchat <- addMeta(obj_cellchat, meta = obj_meta, meta.name = "subtype")  
    obj_cellchat <- setIdent(obj_cellchat, ident.use = "subtype") # set "labels" as default cell identity  
        
    groupSize <- as.numeric(table(obj_cellchat@idents)) # number of cells in each cell group
    unique(obj_cellchat@idents)

    #############################4.加载与设定需要的CellChatDB数据库  
    library(CellChat)
    head(CellChatDB.human)
    CellChatDB <- CellChatDB.human  
    # CellChatDB <- readRDS('/hsfscqjf1/ST_CQ/P23Z28400N0255/yangzongzheng/PCa_public/Results/cellchat/base_data/CellChatDB.human_nichenet.rds')
    
    # CellChatDB$interaction[1:4,1:4]
    showDatabaseCategory(CellChatDB) 
    CellChatDB.use <- CellChatDB  
    obj_cellchat@DB <- CellChatDB.use # set the used database in the object
    #############################5.预处理表达数据以进行细胞间相互作用分析  
    obj_cellchat <- subsetData(obj_cellchat) # subset the expression data of signaling genes for saving computation cost  
    # 将 obj_cellchat 中的 data 内容赋值到 data.raw 中
    obj_cellchat@data.raw <- obj_cellchat@data
    str(obj_cellchat)
    print(nrow(obj_cellchat@idents))
    print(ncol(obj_subset@assays$RNA@data))
    

    # future::plan("sequential")

    # 自定义的 ifelse 函数，避免复制函数对象
my_ifelse <- function(test, yes, no) {
  # 如果 yes 或 no 是函数，则直接返回而不复制
  if (is.function(yes) || is.function(no)) {
    if (test) yes else no
  } else {
    base::ifelse(test, yes, no)
  }
}

# 复制原函数
identifyOverExpressedInteractions_mod <- identifyOverExpressedInteractions

# 创建一个新的环境，并设置父环境为原函数环境
new_env <- new.env(parent = environment(identifyOverExpressedInteractions))

# 在新的环境中设置我们自定义的 ifelse
assign("ifelse", my_ifelse, envir = new_env)

# 修改复制函数的环境
environment(identifyOverExpressedInteractions_mod) <- new_env

# 使用修改后的函数
obj_cellchat <- identifyOverExpressedGenes(obj_cellchat)
obj_cellchat <- identifyOverExpressedInteractions_mod(obj_cellchat)

    
    # obj_cellchat <- smoothData(obj_cellchat, adj = PPI.human)###这一行代码很耗时
    #############################6.推断细胞间相互作用网络与分析  
    # options(future.globals.maxSize = 3000000000)  # 设置最大大小为2000 MB  
    # future::plan("multisession", workers = 3)  
    obj_cellchat@idents <- droplevels(obj_cellchat@idents)

    obj_cellchat <- computeCommunProb(obj_cellchat)###这应该是核心的一行代码，也是耗时的代码  
    obj_cellchat <- filterCommunication(obj_cellchat, min.cells =10)##过滤掉小于10个细胞的胞间通讯网络

    #######在信号通路的水平进一步推测胞间通讯，计算聚合网络  
    obj_cellchat <- computeCommunProbPathway(obj_cellchat)  
    obj_cellchat <- aggregateNet(obj_cellchat)    # Compute the network centrality scores  
    obj_cellchat <- netAnalysis_computeCentrality(obj_cellchat, slot.name = "netP")   
    saveRDS(obj_cellchat,paste0(Source,'_Cellchat.rds'))
}

# --- 并行结束后，恢复默认限制 ---
options(future.globals.maxSize = oMaxSize)          # 恢复原值 :contentReference[oaicite:8]{index=8}