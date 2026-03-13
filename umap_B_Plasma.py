import scanpy as sc
import anndata as ad
import harmonypy as hm
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os
os.chdir("/data/User/yangzongzheng/project/PCa_public/Results/celltype/B_Plasma/")

adata = sc.read_h5ad('/data/User/yangzongzheng/project/PCa_public/data/PCa_umap.h5ad')

# 筛选出 cell_type 为 'B' 或 'Plasma' 的细胞
adata = adata[adata.obs['cell_type']=='B/Plasma']
sc.pp.highly_variable_genes(adata, n_top_genes=2000)
sc.pl.highly_variable_genes(adata)
sc.tl.pca(adata)
sc.pl.pca_variance_ratio(adata, n_pcs=50, log=True)

sc.pl.pca(
    adata,
    color=["sample", "sample", "pct_counts_mt", "pct_counts_mt"],
    dimensions=[(0, 1), (2, 3), (0, 1), (2, 3)],
    ncols=2,
    size=2, save="pca.pdf"
)

# 6. 使用harmony进行批次效应校正
# 在运行PCA之后，可以应用Harmony来纠正批次效应
ho = hm.run_harmony(
    adata.obsm['X_pca'],  # 输入PCA结果
    adata.obs,            # 数据的观测元数据
    'sample'              # 批次效应的列名
)
adata.obsm['X_pca_harmony'] = ho.Z_corr.T

# 7. 使用Harmony校正后的PCA作为新的PCA数据
adata.obsm['X_pca'] = adata.obsm['X_pca_harmony']

# 8. 重新计算邻接图和UMAP
# 使用Harmony校正后的PCA进行后续分析
sc.pp.neighbors(adata, use_rep='X_pca')  # 使用Harmony校正后的PCA进行邻接图计算
sc.tl.umap(adata)  # 计算UMAP

sc.pl.umap(adata, color="sample", size=2, save="sample_umap.pdf")
sc.pl.umap(adata, color="patient", size=2, save="patient_umap.pdf")
# adata = sc.read_h5ad('/data/User/yangzongzheng/project/PCa_public/data/B_Plasma_umap.h5ad')
# 计算不同分辨率的 Leiden 聚类
for res in [0.1, 0.2, 0.4, 0.6, 0.8 , 1.0, 1.2, 1.5]:
    sc.tl.leiden(
        adata,
        resolution=res,
        # flavor="igraph",
        key_added=f"leiden_res_{res:.2f}"
    )

# # 如果 adata.raw 和其 var 中包含 "_index" 列，则重命名它
# if adata.raw is not None and '_index' in adata.raw.var.columns:
#     adata.raw.var = adata.raw.var.rename(columns={'_index': 'new_index_name'})
adata.write("/data/User/yangzongzheng/project/PCa_public/data/B_Plasma_umap.h5ad")

# 可视化UMAP，比较不同分辨率的聚类结果
sc.pl.umap(
    adata,
    color=["leiden_res_0.10", "leiden_res_0.20", "leiden_res_0.40", "leiden_res_0.60", "leiden_res_0.80", "leiden_res_1.00", "leiden_res_1.20", "leiden_res_1.50"],
    legend_loc="on data", save="umap.pdf"
)

genes_to_plot = ['MS4A1', 'IGHD', 'FCRL4', 'CCL4', 'MZB1', 'CD69', 'GPR183', 'STMN1', 'ISG15', 'CXCR4', 'IGHA1', 'IGHA2', 'IGHA1', 'IGKC', 'IGHG1', 'IGHG2', 'IGHG3',
                 'CD52', 'CD79A', 'CD79B', 'CD19', 'IL7R', 'CD34', 'CD37', 'FCRL1', 'IGHM',"CD27", "CD38", "CD80", "CD86", 'CD9']
sc.pl.umap(adata, color=genes_to_plot, save="_GENE.pdf")
marker_genes = {
    "B progenitor cells": ["CD34", "IL7R", "CD45RA"],  # 祖细胞
    "B precursor cells": ["CD19", "IGHD", "FCRL1", "IGHM"],  # 前体
    "Proliferation B cells": ["STMN1", "MKI67", "LTB", "CD37", "CD72"],
    "Transitional B cells": ["ID2", "HMGB2", "CFL1", "FCRL3","IGLL5","FCRL4","SSR4","SEC11C"],
    "Naive CD20+ B": ["MS4A1", "IL4R", "IGHD", "FCRL1", "IGHM", "CD21"],  # 幼稚B细胞
    "Effector B cells": ["CD27", "CD38", "CD80", "CD86"],  # 效应B细胞
    "Activated B cells": ["CD69", "CD9", "CCL3", "CCL4", "CCL5"], 
    "GCB": ["AICDA", "BCL6", "CXCR4", "CXCR5", "CD38"],
    "ILB": [ "GPR183"], 
    "IgM": ["IGHM", "IGLL1"],  # IgM 相关基因
    "IgG": ["IGHG1", "IGHG2", "IGHG3", "IGHG4"],  # IgG 相关基因
    "IgA": ["IGHA1", "IGHA2", "IGHA3"],  # IgA 相关基因
    "IgE": ["IGHE", "CD23", "FCER1G"],  # IgE 相关基因
    "Memory B cell": ["FCRL1", "CD21", "BCL2", "TBX21", "PDCD1", "FAS", "SLAMF7", "TCL1A", "IGLL5", "HSPA1A", "HSP90AA1", "HSPA1B", "HSPB1", "HSPE1"],
    "B cells": ["MS4A1", "ITGB1", "PRDM1", "IRF4", "PAX5", "BCL11A", "BLK", " GPR183", "FCRL4"],  # B细胞
    "Plasma cells": ["MZB1", "HSP90B1", "FNDC3B", "PRDM1", "IGKC", "JCHAIN"],  # 漏斗细胞
    "Plasmablast": ["XBP1", "PRDM1", "PAX5"]  # 等离子母细胞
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

sc.pl.umap(adata, color="Source", size=2, save="Source.pdf")  

# 创建一个映射字典，依据聚类号注释细胞类型
cluster_to_cell_type = {
    '0': 'C0_MatureB_FCRL3', '1': 'C1_ILB_GPR183', '2': 'C2_ActivatedB_CD69',  
    '3': 'C3_PrecursorB_CD19', '4': 'C4_PlasmaB_MZB1', '5': 'C5_ActivatedB_CD86',  
    '6': 'C6_ProgenitorB_CD34'
}

# # 使用 apply 为每个细胞添加细胞类型注释
adata.obs['subtype'] = adata.obs['leiden_res_1.00'].apply(lambda x: cluster_to_cell_type.get(x, 'Unknown'))
sc.pl.umap(adata, color="subtype", size=2, save="cell_type.pdf")
adata.write("/data/User/yangzongzheng/project/PCa_public/data/B_Plasma_umap.h5ad")
# marker_genes = {
#     "Epithelial": ["EPCAM", "KRT19", "CLDN4", "KRT8", "CDH1"],  
#     "Endothelial": ["PECAM1", "VWF", "CDH5", "VIM", "PLVAP"],  
#     "Fibroblast": ["LUM", "FGF7", "RGS5", "COL3A1", "PDGFRA", "CTGF"],  
#     "B/Plasma": ["MS4A1", "MZB1", "PAX5", "IGHM", "IGKC"], 
#     "T/NK": ["CD2", "CD247", "CD3D", "CD3E", "CD3G", "GNLY", "NKG7"],  
#     "Myeloid": ["CD163", "CD68", "C1QC", "HLA-DQA1", "HLA-DQB1"],
#     "Mast": ['CPA3', 'KIT', 'TPSAB1', 'TPSB2']
# }

# # 检查和过滤 marker_genes
# filtered_marker_genes = {}
# for cell_type, genes in marker_genes.items():
#     # 只保留存在于 adata.var_names 的基因
#     filtered_genes = [gene for gene in genes if gene in adata.var_names]
#     if filtered_genes:  # 确保有基因保留下来
#         filtered_marker_genes[cell_type] = filtered_genes

# # 打印过滤后的 marker_genes
# print("过滤后的 marker_genes:")
# for cell_type, genes in filtered_marker_genes.items():
#     print(f"{cell_type}: {genes}")

# # 如果想要保存过滤后的 marker_genes 以便之后使用
# marker_genes = filtered_marker_genes
# # 设置 cell_type 的顺序
# desired_order = ["Epithelial", "Endothelial", "Fibroblast", "B/Plasma", "T/NK", "Myeloid", "Mast"]
# adata.obs['cell_type'] = pd.Categorical(adata.obs['cell_type'], categories=desired_order, ordered=True)
# sc.pl.dotplot(adata, marker_genes, groupby="cell_type", standard_scale="var", save="celltype.pdf")
# # 定义患者类别列表
# Source_list = adata.obs['Source'].unique()
# # 创建子图
# n_cols = 3  # 每行显示的图数
# n_rows = 3  # 总行数

# fig, axes = plt.subplots(n_rows, n_cols, figsize=(30, n_rows * 6))
# axes = axes.flatten()  # 将 axes 转为一维数组便于迭代

# for i, source in enumerate(Source_list):
#     # 根据患者筛选数据
#     source_data = adata[adata.obs['Source'] == source]

#     # 绘制UMAP
#     sc.pl.umap(
#         source_data,
#         color='Bcell_type',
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

# ##百分比柱状图
# cell_type_counts = adata.obs.groupby(['Source', 'Bcell_type']).size()

# # 计算每个分组的细胞总数
# group_totals = adata.obs.groupby('Source').size()

# # 计算占比
# cell_type_proportions = cell_type_counts.divide(group_totals, level='Source')
# print(cell_type_proportions.unstack(fill_value=0))

# ## plot
# import seaborn as sns
# import matplotlib.pyplot as plt

# cell_type_proportions_df = cell_type_proportions.reset_index()
# cell_type_proportions_df.columns = ['Source', 'Bcell_type', 'Proportion']
# # 使用 pandas 的 pivot_table 函数将数据转换为堆叠格式
# pivot_df = cell_type_proportions_df.pivot_table(index='Source', columns='Bcell_type', values='Proportion', aggfunc='sum')

# # 创建图形和坐标轴对象
# fig, ax = plt.subplots(figsize=(8, 6))  # 保持紧凑图形

# # 自定义宽度和柱子位置
# width = 0.8  # 每组柱子的总宽度
# x = np.arange(len(pivot_df))  # 横坐标位置

# # 绘制堆叠柱状图，并使用自定义颜色
# bottom = np.zeros(len(pivot_df))  # 初始化底部高度为0
# for i, column in enumerate(pivot_df.columns):
#     ax.bar(x, pivot_df[column], width, bottom=bottom, label=column)  # 使用get方法从颜色字典中获取颜色，如果没有则使用'gray'
#     bottom += pivot_df[column]  # 更新底部高度


# # 调整横坐标之间的间距
# ax.set_xticks(x)
# ax.set_xticklabels(pivot_df.index, fontsize=10)

# # 设置图形标题和坐标轴标签
# ax.set_title('Cell Type Proportions in Different Groups', fontsize=12)
# ax.set_xlabel('Source', fontsize=10)
# ax.set_ylabel('Proportion', fontsize=10)

# # 设置坐标轴刻度标签的字体大小
# ax.tick_params(axis='both', labelsize=10)

# # 去掉背景网格
# ax.grid(False)

# # 显示图例
# ax.legend(title='Cell Type', loc='center left', bbox_to_anchor=(1, 0.5))

# # 保存图形为PDF文件
# plt.savefig('source_cluster.pdf', format='pdf', dpi=300, bbox_inches='tight')

# # 关闭图形，释放内存
# plt.close()

