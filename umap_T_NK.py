import scanpy as sc
import anndata as ad
import harmonypy as hm
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os
os.environ["OPENBLAS_NUM_THREADS"] = "256"
os.chdir("/data/User/yangzongzheng/project/PCa_public/Results/celltype/T_NK/")

adata = sc.read_h5ad('/data/User/yangzongzheng/project/PCa_public/data/PCa_umap.h5ad')
# # print(adata.obs.columns)

# 筛选出 cell_type 为 'B' 或 'Plasma' 的细胞
adata = adata[adata.obs['cell_type']=='T/NK']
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
# adata = sc.read_h5ad('/data/User/yangzongzheng/project/PCa_public/data/T_NK_umap.h5ad')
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
adata.write("/data/User/yangzongzheng/project/PCa_public/data/T_NK_umap.h5ad")


# 可视化UMAP，比较不同分辨率的聚类结果
sc.pl.umap(
    adata,
    color=["leiden_res_0.10", "leiden_res_0.20", "leiden_res_0.40", "leiden_res_0.60", "leiden_res_0.80", "leiden_res_1.00", "leiden_res_1.20", "leiden_res_1.50"],
    legend_loc="on data", save="umap.pdf"
)

CD8_genes = ["CD3E", "CD3D", "CD8A",   "NCAM1", "KLRD1", "KLRK1", "NCR1", "RORA", "CCL20", "KLRB1", "KLRG1", "IFNG"]
sc.pl.umap(adata, color=CD8_genes, save="CD8_GENE.pdf")
CD4_genes = ["CD4", "CD34", "CD7", "PTCRA", "IL7R", "GATA3","FOXP3", "IL2RA", "CTLA4","CXCR3", "CCR5", "TBX21", "STAT3","CD69", "CD38", "IL2RA"]
sc.pl.umap(adata, color=CD4_genes, save="CD4_GENE.pdf")
marker_genes = {
    # Pro T: 祖 T 细胞
    "Pro T": ["CD34", "CD7", "PTCRA",  "NOTCH1", "CCR9", "TAL1", "GATA3","HSPA1A","HSPA1B","HSPB1"],
    # Pre T: 前 T 细胞
    "Pre T": ["CD3E", "CD3D", "CD8A", "TCRA", "BCL11B", "RAG1", "RAG2"],
    "Naive T": ["IL7R", "CD45RA", "SELL", "CCR7", "TCF7"],  
    "NK": ["CD56", "ZBTB16", "IFNG", "TBX21", "EOMES", "KLRD1", "KLRK1", "NCR1"],
    "Trm": ["CD69","CD103","CXCR6"],
    "CTL": ["CD8A", "CD8B", "PRF1", "GZMB","GZMK","GZMM","GZMH", "GNLY", "IFNG", "CCL4L2","KLRC1","FASL", "NKG7", "TBX21","FCGR3A","IL7R","KLRG1","KLRB1"],
    "Treg": ["CD4","FOXP3", "IL2RA", "CTLA4", "IKZF2", "TGFB1", "IL10", "LRRC32", "CCR4", "CCR8","TNFRSF4","TNFRSF18"],
    "Exhaustion T": ["TIGIT","LAG3","PDCD1", "TIM3","LAYN"],
    "ProliferationT": ["MKI67", "TOP2A", "CDK1", "PCNA", "CDC20", "BUB1", "MYC","STMN1"],
    "ActivatedT": ["CD69", "CD38", "IL2RA", "IFNG", "TNF", "IL2", "ICOS", "CD40LG", "CD137","NR4A1"],
    "Th1": ["IFNG", "TNF", "LTA", "CXCR3", "CCR5", "TBX21", "STAT1", "STAT4"],
    "Th17": ["IL17A", "IL17F", "IL22", "IL21", "CCL20","RORA", "KLRB1", "STAT3","TOX2","CCR6"],
    "TFH": ["CXCR5","CXCL13"],
    "InterferonT": ["ISG15","IFI6","IFIT3","IFIT1"],
    "Cytotoxic": ["NKG7", "PRF1", "GNLY"],
    "NK_related": ["NCAM1", "KLRD1", "KLRK1", "NCR1"],
    "γδ  T cells": ["KLRC2","TRDC","TRGC2"],
    "MemeryT": ["CCL4", "ZFP36", "IL10", "GZMB"],
    "TransitionalT": ["MIAT", "CCL5", "ACTG1"]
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
    '0': 'C0_CD8_CTL_KLRC1', '1': 'C1_CD4_Th17_IL17A', '2': 'C2_CD4_NaiveT_SELL',  
    '3': 'C3_CD8_CTL_KLRG1', '5': 'C4_CD8_CTL_GZMK',  
    '6': 'C5_CD4_Treg_FOXP3', '4': 'NK'
}

# # 使用 apply 为每个细胞添加细胞类型注释
adata.obs['subtype'] = adata.obs['leiden_res_1.00'].apply(lambda x: cluster_to_cell_type.get(x, 'Unknown'))
sc.pl.umap(adata, color="subtype", size=2, save="cell_type.pdf")
adata.write("/data/User/yangzongzheng/project/PCa_public/data/T_NK_umap.h5ad")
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
#         color='T_cell_type',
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
# cell_type_counts = adata.obs.groupby(['Source', 'T_cell_type']).size()

# # 计算每个分组的细胞总数
# group_totals = adata.obs.groupby('Source').size()

# # 计算占比
# cell_type_proportions = cell_type_counts.divide(group_totals, level='Source')
# print(cell_type_proportions.unstack(fill_value=0))

# ## plot
# import seaborn as sns
# import matplotlib.pyplot as plt

# cell_type_proportions_df = cell_type_proportions.reset_index()
# cell_type_proportions_df.columns = ['Source', 'T_cell_type', 'Proportion']
# # 使用 pandas 的 pivot_table 函数将数据转换为堆叠格式
# pivot_df = cell_type_proportions_df.pivot_table(index='Source', columns='T_cell_type', values='Proportion', aggfunc='sum')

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

# marker_genes = {
#     "T cell": ["CD3D", "CD3E", "CD8A", "CD8B", "CD4"],
#     "Naive T": ["SELL", "CCR7", "TCF7"], 
#     "Th17": ["RORA", "STAT1"],
#     "ActivedT": ["NRS4B1", "HSPA1A","HSPA1B"],
#     "CTL": ["GZMK", "KLRG1"],
#     "Exhaustion T": ["LAG3","PDCD1", "TIM3"],
#     "InterferonT": ["ISG15","IFNG","STAT4"],
#     "TransitionalT": ["KLRB1", "KLRC1", "CCL5"],
#     "γδ T cells": ["TRDC","TRGC2"],
#     "NK": ["KLRD1","GZMB","GZMM","GZMH", "NKG7"],
#     "Treg": ["FOXP3", "IL2RA", "CTLA4", "TNFRSF4","TNFRSF18"]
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

# sc.pl.dotplot(adata, marker_genes, groupby="T_cell_type", standard_scale="var", save="_Tcelltype.pdf")