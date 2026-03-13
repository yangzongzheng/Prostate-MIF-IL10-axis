import scanpy as sc
import anndata as ad
import harmonypy as hm
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os
os.environ["OPENBLAS_NUM_THREADS"] = "100"
os.chdir("/data/User/yangzongzheng/project/PCa_public/Results/celltype/Myeloid/")

adata = sc.read_h5ad('/data/User/yangzongzheng/project/PCa_public/data/PCa_umap.h5ad')
# # # print(adata.obs.columns)
adata1 = adata[adata.obs['cell_type'].isin(['Myeloid', 'Mast'])].copy()
# 筛选出 cell_type 为 'B' 或 'Plasma' 的细胞
adata = adata[adata.obs['cell_type']=='Myeloid']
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
# adata = sc.read_h5ad('/data/User/yangzongzheng/project/PCa_public/data/Myeloid_umap.h5ad')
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
adata.write("/data/User/yangzongzheng/project/PCa_public/data/Myeloid_umap.h5ad")


# 可视化UMAP，比较不同分辨率的聚类结果
sc.pl.umap(
    adata,
    color=["leiden_res_0.10", "leiden_res_0.20", "leiden_res_0.40", "leiden_res_0.60", "leiden_res_0.80", "leiden_res_1.00", "leiden_res_1.20", "leiden_res_1.50"],
    legend_loc="on data", save="umap.pdf"
)

genes_to_plot = ["APOE","SPP1", "CSF1R", "CD68", "CD163","CD14", "FCGR3A","MRC1","C1QA","C1QB","C1QC","CLEC9A","CLEC10A","LAMP3",
                 "GZMB","IDO1","CD1C","AXL", "TGFB1","SEPP1", "MPO", "ELANE","IL3RA","MKI67","TOP2A","SERPINA1","GPR183","IL1B","AXL","GPR34","APOC1","SELL","BAG3","CXCL3","CXCL8","IL1R2"]
sc.pl.umap(adata, color=genes_to_plot, save="_GENE.pdf")
marker_genes = {
    "Myeloid": ["CD34", "CD38", "CD123", "CD117", "CD45RA"],
    # Monocytes: 单核细胞及其亚型
    "Mono_Classical": ["CD14", "LYZ", "S100A8", "S100A9", "VCAN","TNF", "FCN1"],
    "Mono_NonClassical": ["FCGR3A", "FCGR3B", "TCF7L2", "LYN","FCGR3A","LILAR1"],
    "DEG": ["CCL20","CXCL2","CCL3","CCL3L1","CCL4L2","MKI67","CD1C","CCL22","CD1A","CD1E","CXCL9","CXCL10","CCL5","NKG7"],
    # Macrophages: 巨噬细胞亚型
    "TAM": ["APOE", "TREM2", "FABP5", "SPP1", "CSF1R", "CD68", "CD163","INHBA", "LYZ","MRC1","C1QA","C1QB","C1QC",
            "IL10", "TGFB1","SEPP1", "AHSP","GPR183","IL1B","AXL","GPR34","APOC1","SELL","BAG3","CXCL3","CXCL8","IL1R2"],
    
    # Dendritic Cells: 树突细胞及其亚型
    "cDC1": ["XCR1", "CLEC9A", "BATF3", "IRF8", "HLA-DRA", "CD74"],
    "cDC2": ["CD1C", "FCER1A", "CD11c", "HLA-DRA", "CLEC10A"],
    "cDC3_LAMP3": ["LAMP3", "CCR7", "HLA-DRA", "CD74", "IL12B", "IFNGR1"],
    "pDC": ["CLEC4C", "IL3RA", "LILRA4", "GZMB", "IRF7", "NRP1"],

    # Other Myeloid Cells: 其他髓系细胞
    "MDSCs (Myeloid-Derived Suppressor Cells)": ["ARG1", "NOS2", "S100A8", "S100A9", "CD11b", "CD14", "CD15", "CXCR2"],
    "Eosinophils": ["IL5RA", "CCR3", "CLC", "PRG2", "RNASE2", "EPX", "GATA2"],
    "Basophils": ["FCER1A", "KIT", "IL3RA", "CD203C", "CCR3", "TPSAB1", "HDC"],

    # Langerhans Cells: 朗格汉斯细胞
    "Langerhans Cells": ["CD207", "HLA-DRB", "ITGAX", "ITGAM", "CCR7", "CD1A"],
    "HLA": ["HLA-A", "HLA-B", "HLA-C","HLA-DRA","HLA-DRB1", "HLA-DRB2","HLA-DQA1", "HLA-DQB1","HLA-G", "HLA-E", "HLA-F"],
    "S100_Family": ["S100A1", "S100A2", "S100A3", "S100A4", "S100A5", "S100A6", "S100A7", "S100A7A", "S100A8", "S100A9", 
                    "S100A10", "S100A11", "S100A12", "S100A13"],
    "Osteoclasts": ["MMP9", "SPP1", "CTSK", "ACP5", "CD68", "CKB", "RAB13", "IBSP", "TCIRG1"], # 破骨细胞
    # Neutrophils: 中性粒细胞
    "Neutrophils": ["CXCR2", "CXCL8", "MPO", "ELANE", "CEACAM8", "CSF3R", "FCGR3B", "LTF"]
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

sc.pl.dotplot(adata, marker_genes, groupby="leiden_res_0.80", standard_scale="var", save="0.80_allcelltype.pdf")

sc.pl.umap(adata, color="Source", size=2, save="Source.pdf")  

# 创建一个映射字典，依据聚类号注释细胞类型
cluster_to_cell_type = {
    '0': 'C8_Marco_ILR2', '1': 'C4_Marco_TNF', '2': 'C9_Marco_IL1B', '3': 'C7_Langerhans_CD207',
    '4': 'C5_DC_CLEC9A', '5': 'C0_Early_Myeloid', '6': 'C2_Neutro_MPO', '7': 'C3_Mono_FCGR3A', 
    '8': 'C1_pDC_CLEC4C', '9': 'C6_DC_CCR7', '10': 'C10_Osteoclasts_ACP5'
}

# # 使用 apply 为每个细胞添加细胞类型注释
adata.obs['subtype'] = adata.obs['leiden_res_0.80'].apply(lambda x: cluster_to_cell_type.get(x, 'Unknown'))
sc.pl.umap(adata, color="subtype", size=2, save="cell_type.pdf")
adata.write("/data/User/yangzongzheng/project/PCa_public/data/Myeloid_umap.h5ad")
# 定义患者类别列表
Source_list = adata.obs['Source'].unique()
# 创建子图
n_cols = 3  # 每行显示的图数
n_rows = 3  # 总行数

fig, axes = plt.subplots(n_rows, n_cols, figsize=(30, n_rows * 6))
axes = axes.flatten()  # 将 axes 转为一维数组便于迭代

for i, source in enumerate(Source_list):
    # 根据患者筛选数据
    source_data = adata[adata.obs['Source'] == source]

    # 绘制UMAP
    sc.pl.umap(
        source_data,
        color='Myeloid_type',
        ax=axes[i]
    )
    axes[i].set_title(f'Source: {source}', fontsize=16)

# 移除多余的子图
for j in range(i + 1, len(axes)):
    fig.delaxes(axes[j])

# 调整布局并保存图片
plt.tight_layout()
plt.savefig('Source_cell_type_umap.pdf')
plt.show()

##百分比柱状图
cell_type_counts = adata.obs.groupby(['Source', 'Myeloid_type']).size()

# 计算每个分组的细胞总数
group_totals = adata.obs.groupby('Source').size()

# 计算占比
cell_type_proportions = cell_type_counts.divide(group_totals, level='Source')
print(cell_type_proportions.unstack(fill_value=0))

## plot
import seaborn as sns
import matplotlib.pyplot as plt

cell_type_proportions_df = cell_type_proportions.reset_index()
cell_type_proportions_df.columns = ['Source', 'Myeloid_type', 'Proportion']
# 使用 pandas 的 pivot_table 函数将数据转换为堆叠格式
pivot_df = cell_type_proportions_df.pivot_table(index='Source', columns='Myeloid_type', values='Proportion', aggfunc='sum')

# 创建图形和坐标轴对象
fig, ax = plt.subplots(figsize=(8, 6))  # 保持紧凑图形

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

###########
import scanpy as sc
import anndata as ad
import harmonypy as hm
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os
os.environ["OPENBLAS_NUM_THREADS"] = "64"
os.chdir("/data/User/yangzongzheng/project/PCa_public/Results/celltype/Myeloid/and_Mast/")
adata = sc.read_h5ad('/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5ad')
adata = adata[adata.obs['cell_type'].isin(['Myeloid', 'Mast'])]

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
sc.pl.umap(adata, color="subtype", size=2, save="cell_type.pdf")
sc.pl.umap(adata, color="Source", size=2, save="Source.pdf")  
adata.write("/data/User/yangzongzheng/project/PCa_public/data/Myeloid_all_umap.h5ad")