import scanpy as sc
import anndata as ad
import harmonypy as hm
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os
os.environ["OPENBLAS_NUM_THREADS"] = "200"
os.chdir("/data/User/yangzongzheng/project/PCa_public/Results/celltype/all_umap/")

adata = sc.read_h5ad('/data/User/yangzongzheng/project/PCa_public/data/PCa_normalize.h5ad')
adata.obs['sample'] = adata.obs['sample'].replace('P51-T', 'P51_T')

def removeBiasGenes(adata):
    MTgenes = adata.var_names.str.startswith('MT')
    RPgenes = adata.var_names.str.startswith('RP') & adata.var_names.str.contains('-')
    RPgenes2 = adata.var_names.str.contains('^RP[SL]')
    HSPgenes = adata.var_names.str.contains('HSP')  # Remove genes with 'HSP' in their names
    remove_genes = MTgenes | RPgenes | RPgenes2 | HSPgenes
    keep = ~remove_genes
    return adata[:, keep]

# 应用函数
adata = removeBiasGenes(adata)

sc.pp.normalize_total(adata)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="sample")
sc.pl.highly_variable_genes(adata)
sc.tl.pca(adata)
sc.pl.pca_variance_ratio(adata, n_pcs=50, log=True)

sc.pl.pca(
    adata,
    color=["sample", "sample", "pct_counts_mt", "pct_counts_mt"],
    dimensions=[(0, 1), (2, 3), (0, 1), (2, 3)],
    ncols=2,
    size=2,save="pca.pdf"
)

# 6. 使用harmony进行批次效应校正
# 在运行PCA之后，可以应用Harmony来纠正批次效应
ho = hm.run_harmony(
    adata.obsm['X_pca'],
    adata.obs,
    'sample'
)

# 确认 ho 对象有 Z_corr 属性再赋值
adata.obsm['X_pca_harmony'] = ho.Z_corr.T.copy()  # 加 copy() 更保险


# 7. 使用Harmony校正后的PCA作为新的PCA数据
adata.obsm['X_pca'] = adata.obsm['X_pca_harmony']

# 8. 重新计算邻接图和UMAP
# 使用Harmony校正后的PCA进行后续分析
sc.pp.neighbors(adata, use_rep='X_pca')  # 使用Harmony校正后的PCA进行邻接图计算
sc.tl.umap(adata)  # 计算UMAP


sc.pl.umap(adata, color="sample", size=2, save="sample_umap.pdf")
sc.pl.umap(adata, color="patient", size=2, save="patient_umap.pdf")
# adata = sc.read_h5ad('/data/User/yangzongzheng/project/PCa_public/data/PCa_umap.h5ad')

# 循环计算 Leiden 聚类
for res in [0.1, 0.2, 0.4, 0.6, 0.8 , 1.0, 1.2, 1.5]:
    sc.tl.leiden(
        adata, key_added=f"leiden_res_{res:4.2f}", resolution=res
    )

# 保存结果
adata.write("/data/User/yangzongzheng/project/PCa_public/data/PCa_umap.h5ad")

# 可视化UMAP，比较不同分辨率的聚类结果
sc.pl.umap(
    adata,
    color=["leiden_res_0.10", "leiden_res_0.20", "leiden_res_0.40", "leiden_res_0.60", "leiden_res_0.80", "leiden_res_1.00", "leiden_res_1.20", "leiden_res_1.50"],
    legend_loc="on data", save="umap.pdf"
)
genes_to_plot = ["EPCAM", "KRT19","MKI67", "HBA1","PECAM1", "VWF", "COL3A1", "VIM","FCN1", "CD14","FCGR3A",'CPA3', 'KIT']
immune_to_plot = ["APOE", "C1QA", "C1QB", "C1QC", "MPO","CD3D", "CD3E", "CD3G", "CD4","GZMB", "GZMK","MS4A1","MZB1","GNLY", "NKG7"]
sc.pl.umap(adata, color=genes_to_plot, save="_GENE.pdf")
sc.pl.umap(adata, color=immune_to_plot, save="_immuneGENE.pdf")
Neuroendocrine_epithelial_cells = ["CHGA", "SYP", "NEFL", "VIM", "NCAM1", "SST", "VIPR1", "VIPR2", "DBH"]
sc.pl.umap(adata, color=Neuroendocrine_epithelial_cells, save="_Neuro_GENE.pdf")
marker_genes = {
    "Epith": ["EPCAM", "KRT19", "CLDN4", "KRT8", "MUC1", "CDH1"],  # 上皮细胞
    "Erythroblast": ["MKI67", "HBA1", "HBB"],  # 红细胞前体
    "Proerythroblast": ["CDK6", "SYNGR1", "HBM", "GYPA"],  # 原红细胞
    "Endothelial": ["PECAM1", "CLO1A2", "VWF", "CDH5", "PLVAP"], # 内皮细胞
    "Fibroblast": ["LUM", "FGF7", "MME", "RGS5", "ATAC2","FSP1", "COL3A1", "VIM", "PDGFRA", "CTGF"],  # 成纤维细胞
    "Osteoblasts": ["RUNX2","SP7","ALPL","BGLAP", "SPP1", "IBSP", "EBF1", "DCN", "LUM", "MGP", "PCOLCE", "CEPP1", "NNMT", "BGN", "PDGFRA", 
                    "IBSP", "COL", "CALD1", "COL3A1", "COL1A2", "RYNX2"],# 成骨细胞
    "CD14+ Mono": ["FCN1", "CD14"],  # CD14+ 单核细胞
    "CD16+ Mono": ["TCF7L2", "FCGR3A", "LYN"],  # CD16+ 单核细胞
    "Mast cells": ['CPA3', 'CST3', 'KIT', 'TPSAB1', 'TPSB2'],  # 肥大细胞
    "Macrophages": ["ALOX5", "APOE", "C1QA", "C1QB", "C1QC", "CCL20", "CCL4", "CCR2", "CD14", "CD163", "CD209", "CD68", 
                    "CD81", "CSF1R", "EREG", "F13A1", "IDO1", "IL1B", "IL1RN", "INHBA", "LGALS2", "LILRB1", "LYVE1", 
                    "MAFB", "NLRP3", "PLAC8", "PLTP", "SELENOP", "SEPP1", "STAB1", "TREM2", "VSIG4"],  # 巨噬细胞
    "DCs": ["AXL", "BATF3", "CCL22", "CCR7", "CD1A", "CD1C", "CD207", "CD74", "CLEC10A", "CLEC4C", "CLEC9A", "CXCL10", 
            "CXCL9", "FCER1A", "FCGR3A", "FLT3", "FSCN1", "GZMB", "HLA-DQA1", "IDO1", "IL3RA", "LAMP3", "LILRA4", "MKI67", 
            "PIGR", "PRDM16", "RORC", "S100B", "SERPINA1", "SIGLEC6", "TOP2A", "XCR1"],  # 树突状细胞
    "Osteoclasts": ["MMP9", "SPP1", "CTSK", "ACP5", "CD68", "CKB", "RAB13", "IBSP", "TCIRG1"], # 破骨细胞
    "T cells": ["CCR6", "CCR7", "CD2", "CD247", "CD3D", "CD3E", "CD3G", "CD4", "CD40LG", "CD69", "CD8A", "CTLA4", "CXCL13", 
                "CXCR3", "CXCR5", "FOXP3", "GATA3", "GNLY", "GZMA", "GZMK", "HAVCR3", "ICOS", "IL13", "IL17A", "IL22", 
                "IL2RA", "IL5", "IL7R", "KLRC1", "KLRC2", "KLRF1", "LAG3", "LEF1", "MKI67", "NKG7", "PDCD1", "PRF1", "SELL", 
                "SLC4A10", "STAT3", "TBX21", "TIGIT", "TNFRSF9", "TOB1", "TRAC", "TRBC1", "TRBC2", "TRDC", "TRGC2", "XCL1", 
                "ZNF683"],  # T细胞
    "Naive T cells": ["LEF1", "CCR7", "TCF7"],  # 初始T细胞
    "Treg": ["FOXP3", "IL2RA", "CCR4", "CD25"],  # 调节性T细胞
    "Th1": ["TBX21", "IFNG", "STAT4", "CXCR3"],  # Th1细胞
    "Memory T cells": ["CD44", "CCR7", "IL7R", "GZMK"],  # 记忆T细胞
    "Th2": ["GATA3", "IL4", "IL5", "IL13"],  # Th2细胞
    "Th17": ["RORC", "IL17A", "IL22"],  # Th17细胞
    "Naive CD20+ B": ["MS4A1", "IL4R", "IGHD", "FCRL1", "IGHM"],  # 初始B细胞
    "B cells": ["MS4A1", "ITGB1", "COL4A4", "PRDM1", "IRF4", "PAX5", "BCL11A", "BLK", "IGHD", "IGHM"],  # B细胞
    "Plasma cells": ["MZB1", "HSP90B1", "FNDC3B", "PRDM1", "IGKC", "JCHAIN"],  # 漏斗细胞
    "Plasmablast": ["XBP1", "PRDM1", "PAX5"],  # 等离子母细胞
    "NK": ["GNLY", "NKG7", "CD247", "FCER1G", "TYROBP", "KLRG1", "FCGR3A"],  # NK细胞
    "HSP": ["HSPA1A", "HSP90AA1", "HSP90B1", "HSPA1B", "HSPB1", "HSPE1"]
}

# 检查和过滤 marker_genes
filtered_marker_genes = {}
for cell_type, genes in marker_genes.items():
    # 只保留存在于 adata.var_names 的基因
    filtered_genes = [gene for gene in genes if gene in adata.var_names]
    if filtered_genes:  # 确保有基因保留下来
        filtered_marker_genes[cell_type] = filtered_genes

# 打印过滤后的 marker_genes
print("过滤后的 marker_genes:")
for cell_type, genes in filtered_marker_genes.items():
    print(f"{cell_type}: {genes}")

# 如果想要保存过滤后的 marker_genes 以便之后使用
marker_genes = filtered_marker_genes

sc.pl.dotplot(adata, marker_genes, groupby="leiden_res_1.00", standard_scale="var", save="1.00_allcelltype.pdf")
# 获取所有唯一的 sample 元素
unique_samples = adata.obs['sample'].unique()

# 输出所有唯一的 sample 元素
print("Unique samples:", unique_samples)

# 创建分类函数
def add_annotation(sample_name):
    if sample_name.endswith('_N'):
        return 'Normal'
    elif sample_name.endswith('_A'):
        return 'Adjacent'
    elif sample_name.endswith('_T'):
        return 'Tumor'
    elif sample_name.endswith('_MTB'):
        return 'BMT'
    elif sample_name.endswith('_IBM'):
        return 'IBM'
    elif sample_name.endswith('_BBM'):
        return 'BBM'
    elif sample_name.endswith('_DBM'):
        return 'DBM'
    else:
        return 'Unknown'  # 对于没有匹配到的情况，可以返回'Unknown'

# 使用 apply 将注释信息添加到 'annotation' 列
adata.obs['Source'] = adata.obs['sample'].apply(add_annotation)

sc.pl.umap(adata, color="Source", size=0.5, save="Source.pdf")  

# 创建一个映射字典，依据聚类号注释细胞类型
cluster_to_cell_type = {
    '2': 'Epithelial', '10': 'Epithelial', '12': 'Epithelial', '17': 'Epithelial', '19': 'Epithelial',  # Epithelium
    '7': 'Fibroblast', '16': 'Fibroblast', # Fibroblast
    '8': 'Endothelial',  # Endothelial Cells
    '15': 'Erythroid', 
    '11': 'Mast', 
    '3': 'Myeloid', '6': 'Myeloid', '18': 'Myeloid','20': 'Myeloid', # Myeloid Cells
    '5': 'B/Plasma', '13': 'B/Plasma', 
    '0': 'T/NK','1': 'T/NK', '4': 'T/NK','9': 'T/NK','14': 'T/NK'# Lymphoid Cells
}
adata = adata[~adata.obs['leiden_res_1.00'].isin(["20"]), :]

# 使用 apply 为每个细胞添加细胞类型注释
adata.obs['cell_type'] = adata.obs['leiden_res_1.00'].apply(lambda x: cluster_to_cell_type.get(x, 'Unknown'))
sc.pl.umap(adata, color="cell_type", size=1, save="cell_type.pdf")
adata.write("/data/User/yangzongzheng/project/PCa_public/data/PCa_umap.h5ad")

marker_genes = {
    "Epithelial": ["EPCAM", "KRT19", "CLDN4", "KRT8", "CDH1"],  
    "Endothelial": ["PECAM1", "VWF", "CDH5", "PLVAP"],  
    "Fibroblast": ["LUM", "FGF7", "RGS5", "COL3A1", "PDGFRA"],  
    "B/Plasma": ["MS4A1", "MZB1", "PAX5", "IGHM"], 
    "T/NK": ["CD2", "CD3D", "CD3E", "CD3G", "GNLY", "NKG7"], 
    "Myeloid": ["CD163", "CD68", "C1QC"],
    "Mast": ['CPA3', 'KIT', 'TPSAB1', 'TPSB2']
}

# 检查和过滤 marker_genes
filtered_marker_genes = {}
for cell_type, genes in marker_genes.items():
    # 只保留存在于 adata.var_names 的基因
    filtered_genes = [gene for gene in genes if gene in adata.var_names]
    if filtered_genes:  # 确保有基因保留下来
        filtered_marker_genes[cell_type] = filtered_genes

# 打印过滤后的 marker_genes
print("过滤后的 marker_genes:")
for cell_type, genes in filtered_marker_genes.items():
    print(f"{cell_type}: {genes}")

# 如果想要保存过滤后的 marker_genes 以便之后使用
marker_genes = filtered_marker_genes
# 设置 cell_type 的顺序
desired_order = ["Epithelial", "Endothelial", "Fibroblast", "B/Plasma", "T/NK", "Myeloid", "Mast"]
adata.obs['cell_type'] = pd.Categorical(adata.obs['cell_type'], categories=desired_order, ordered=True)
sc.pl.dotplot(adata, marker_genes, groupby="cell_type", standard_scale="var", save="celltype.pdf")
# 定义患者类别列表
Source_list = adata.obs['Source'].unique()
# # 创建子图
# n_cols = 3  # 每行显示的图数
# n_rows = 3  # 总行数

# fig, axes = plt.subplots(n_rows, n_cols, figsize=(20, n_rows * 6))
# axes = axes.flatten()  # 将 axes 转为一维数组便于迭代

# for i, source in enumerate(Source_list):
#     # 根据患者筛选数据
#     source_data = adata[adata.obs['Source'] == source]

#     # 绘制UMAP
#     sc.pl.umap(
#         source_data,
#         color='cell_type',
#         ax=axes[i]
#     )
#     axes[i].set_title(f'Source: {source}', fontsize=16)

# # 移除多余的子图
# for j in range(i + 1, len(axes)):
#     fig.delaxes(axes[j])

# # 调整布局并保存图片
# plt.tight_layout()
# plt.savefig('Source_cell_type_umap.pdf')
# plt.show()
for src in Source_list:
    # 1. 分出子集
    adata_sub = adata[adata.obs['Source'] == src].copy()
    
    # 2. 重新做 PCA、构建邻接图和 UMAP
    # sc.pp.pca(adata_sub, n_comps=50)
    # sc.pp.neighbors(adata_sub, n_neighbors=15, n_pcs=20)
    # sc.tl.umap(adata_sub)
    
    # 3. 绘制并保存
    sc.pl.umap(
        adata_sub,
        color='cell_type',           # 可以改成你关注的其它注释列
        title=f'UMAP — Source = {src}',
        save=f'_UMAP_Source_{src}.pdf'  # 会输出到当前工作目录下的 figures 文件夹
    )
    plt.close()

##百分比柱状图
cell_type_counts = adata.obs.groupby(['Source', 'cell_type']).size()

# 计算每个分组的细胞总数
group_totals = adata.obs.groupby('Source').size()

# 计算占比
cell_type_proportions = cell_type_counts.divide(group_totals, level='Source')
print(cell_type_proportions.unstack(fill_value=0))

## plot
import seaborn as sns
import matplotlib.pyplot as plt

cell_type_proportions_df = cell_type_proportions.reset_index()
cell_type_proportions_df.columns = ['Source', 'cell_type', 'Proportion']
# 使用 pandas 的 pivot_table 函数将数据转换为堆叠格式
pivot_df = cell_type_proportions_df.pivot_table(index='Source', columns='cell_type', values='Proportion', aggfunc='sum')

# 创建图形和坐标轴对象
fig, ax = plt.subplots(figsize=(6, 6))  # 保持紧凑图形

# 自定义宽度和柱子位置
width = 0.8  # 每组柱子的总宽度
x = np.arange(len(pivot_df))  # 横坐标位置

# 绘制堆叠柱状图，并使用自定义颜色
bottom = np.zeros(len(pivot_df))  # 初始化底部高度为0
for i, column in enumerate(pivot_df.columns):
    ax.bar(x, pivot_df[column], width, bottom=bottom, label=column)  # 使用get方法从颜色字典中获取颜色，如果没有则使用'gray'
    bottom += pivot_df[column]  # 更新底部高度


# 调整横坐标之间的间距
ax.set_xticks(x)
ax.set_xticklabels(pivot_df.index, fontsize=10)

# 设置图形标题和坐标轴标签
ax.set_title('Cell Type Proportions in Different Groups', fontsize=12)
ax.set_xlabel('Source', fontsize=10)
ax.set_ylabel('Proportion', fontsize=10)

# 设置坐标轴刻度标签的字体大小
ax.tick_params(axis='both', labelsize=10)

# 去掉背景网格
ax.grid(False)

# 显示图例
ax.legend(title='Cell Type', loc='center left', bbox_to_anchor=(1, 0.5))

# 保存图形为PDF文件
plt.savefig('source_cluster.pdf', format='pdf', dpi=300, bbox_inches='tight')

# 关闭图形，释放内存
plt.close()

def create_cell_count_table(adata):
    # 创建一个包含样本名和细胞类型的交叉表
    cell_count_table = pd.crosstab(adata.obs['sample'], adata.obs['cell_type'])
    return cell_count_table

# 假设你已经加载了 adata 对象
# adata = anndata.read_h5ad('your_data.h5ad')
cell_count_table = create_cell_count_table(adata)

# 将表格保存为 CSV 文件
try:
    cell_count_table.to_csv('cell_count_table.csv')
    print("表格已成功保存为 cell_count_table.csv")
except Exception as e:
    print(f"保存文件时出现错误: {e}")

