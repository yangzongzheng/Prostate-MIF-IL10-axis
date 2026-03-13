import scanpy as sc
import numpy as np
import pandas as pd
import seaborn as sns
import anndata as ad
import matplotlib.pyplot as plt
import os
os.chdir("/hsfscqjf1/ST_CQ/P23Z28400N0255/yangzongzheng/PCa_public/Results/UMAP/subtype/immune_environment/figure/")
# 假设你的adata1, adata2, adata3都已经准备好了
# 合并adata1, adata2, adata3的.obs['Bcell_type'], ['Tcell_type'], ['Myeloid_type']为adata.obs['subtype']
adata1 = sc.read_h5ad('/hsfscqjf1/ST_CQ/P23Z28400N0255/zhangqian/prjPhD_PCA/result/1.2_merge/subtype/B_Plasma_umap.h5ad')
adata2 = sc.read_h5ad('/hsfscqjf1/ST_CQ/P23Z28400N0255/zhangqian/prjPhD_PCA/result/1.2_merge/subtype/T_NK_umap.h5ad')
adata3 = sc.read_h5ad('/hsfscqjf1/ST_CQ/P23Z28400N0255/zhangqian/prjPhD_PCA/result/1.2_merge/subtype/Myeloid_umap.h5ad')

# 合并数据集 adata1, adata2 和 adata3
adata_combined = ad.concat([adata1, adata2, adata3], join='outer', label='immune', keys=['adata1', 'adata2', 'adata3'])

# 确保 Bcell_type, T_cell_type, Myeloid_type 列的类别集一致（转换为字符串）
adata_combined.obs['Bcell_type'] = adata_combined.obs['Bcell_type'].astype(str)
adata_combined.obs['T_cell_type'] = adata_combined.obs['T_cell_type'].astype(str)
adata_combined.obs['Myeloid_type'] = adata_combined.obs['Myeloid_type'].astype(str)

# 创建一个 'subtype' 列来表示每个细胞类型
adata_combined.obs['subtype'] = (
    adata_combined.obs['Bcell_type']
    .fillna(adata_combined.obs['T_cell_type'])
    .fillna(adata_combined.obs['Myeloid_type'])
)

# 假设 adata_combined 已经准备好并进行了处理
# 计算每个细胞类型的百分比
cell_type_counts = adata_combined.obs.groupby(['sample', 'subtype']).size().unstack(fill_value=0)
cell_type_percentage = cell_type_counts.div(cell_type_counts.sum(axis=1), axis=0) * 100  # 转换为百分比

# 为 Source 创建有效的颜色映射
source_mapping = {
    'Normal': '#208942',
    'Adjacent': '#282E6A',
    'Tumor': '#D61F26',
    'BBM': '#899ED1',
    'DBM': '#FEE601',
    'IBM': '#F27D2A',
    'BMT': '#88288F'
}

# 创建列注释：将 'Source' 列作为列注释并映射为颜色
column_annotation = adata_combined.obs[['sample', 'Source']].drop_duplicates().set_index('sample')['Source']
# 处理 Categorical 类型，先添加 'grey' 为类别
if column_annotation.dtype.name == 'category':
    column_annotation = column_annotation.cat.add_categories('grey')

# 将类别映射到颜色
column_colors = column_annotation.map(source_mapping).fillna('grey')  # 用灰色填充无效值

# 检查是否有重复的样本名
if column_colors.index.duplicated().any():
    # 如果存在重复的样本名，给它们分配唯一的颜色
    column_colors = column_colors.groupby(column_colors.index).first()  # 保留每个样本的第一个颜色

# 使用 seaborn 的 clustermap 绘制热图
plt.figure(figsize=(12, 8))

sns.clustermap(
    cell_type_percentage,
    cmap='viridis', 
    annot=True, 
    cbar_kws={'label': 'Percentage (%)'},
    linewidths=0.5, 
    linecolor='black',
    row_cluster=True, 
    col_cluster=True,
    col_colors=column_colors,  # 添加有效的列颜色注释
    figsize=(12, 8)
)

# 设置标题和标签
plt.title('Cell Type Percentage per Sample')
plt.xlabel('Sample')
plt.ylabel('Cell Type')

# 保存图形为 PDF
plt.savefig('cell_type_percentage_clustermap.pdf', format='pdf', dpi=300)

# 显示图形
plt.show()