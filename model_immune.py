import scanpy as sc
import pandas as pd
import numpy as np
import seaborn as sns
import os
import matplotlib.pyplot as plt

os.chdir("/hsfscqjf1/ST_CQ/P23Z28400N0255/yangzongzheng/PCa_public/Results/UMAP/model/")
# 读取单细胞数据
adata = sc.read_h5ad("/hsfscqjf1/ST_CQ/P23Z28400N0255/zhangqian/prjPhD_PCA/result/1.2_merge/subtype/all_immune_sub.h5ad")

# 确保 'immune_model' 列存在
if 'immune_model' not in adata.obs:
    adata.obs['immune_model'] = 0  # 先初始化为0或其他默认值

# 定义需要设置的细胞类型和对应的值
target_types = {
    'C2_pDC': '1',#1
    'C2_ImmatureB_1': '1',
    'C6_PlasmaB_2': '1',
    'C10_Marco_CXCL8': '2',#2
    'C5_PlasmaB_1': '2',
    'C17_CD14_Mono_5': '2',
    'C22_CD16_Mono_2': '2',
    'C15_CD14_Mono_3': '3',#3
    'C16_CD14_Mono_4': '3',
    'C21_CD16_Mono_1': '3',
    'C7_PlasmaB_3': '3',
    'C10_PlasmaB_6': '3',
    'C12_Neutro': '3',
    'C14_CD14_Mono_2': '3',
    'C2_CD4_Th17': '4',#4
    'C8_PlasmaB_4': '4',
    'C3_ImmatureB_2': '4',
    'C9_PlasmaB_5': '4',
    'C4_ImmatureB_3': '4',
    'C13_CD14_Mono_1': '4',
    'C8_CD8_CTL_IFNG': '5',#5
    'C3_CD4_Naive': '5',
    'C5_CD8_CTL_GZMK': '5',
    'C20_CD14_Mono_8': '6',#6
    'C18_CD14_Mono_6': '6',
    'C3_DC_1': '6',
    'C19_CD14_Mono_7': '6',
    'C5_DC_3': '6',
    'C8_Marco_SEPP1': '6',
    'C11_Marco_other': '6',
    'C1_GMPs': '6',
    'C6_Marco_SPP1': '6',
    'C7_Marco_CXCL9': '6',
    'C4_DC_2': '6',
    'C9_Marco_TNF': '6',
    'C7_CD8_CTL_KLRB1': '7',#7
    'C0_MemeryB_HSPs': '7',
    'C1_CD4_Trm': '7',
    'C6_CD8_CTL_KLRC1': '8',#8
    'C9_CD8_Active_HSPs': '8',
    'C1_ActiveB_CD69': '8',
    'C0_CD4_Treg': '8',
    'C4_CD8_CTL_KLRG1': '8',
    'Mast': '8',
    'NK': '8'
}


# 更新 immune_model
for cell_type, model_value in target_types.items():
    # 检查细胞类型是否在 'immune_type' 中
    if cell_type in adata.obs['immune_type'].values:
        # 更新对应的 immune_model 值
        adata.obs.loc[adata.obs['immune_type'] == cell_type, 'immune_model'] = model_value
    else:
        # 输出不存在的细胞类型，方便排查
        print(f"警告: '{cell_type}' 在 'immune_type' 列中未找到!")
# 确保 immune_model 最终格式为字符串
adata.obs['immune_model'] = adata.obs['immune_model'].astype(str)

# 更新 immune_model
missing_types = []
for cell_type, model_value in target_types.items():
    if cell_type in adata.obs['immune_type'].unique():
        adata.obs.loc[adata.obs['immune_type'] == cell_type, 'immune_model'] = model_value
    else:
        missing_types.append(cell_type)

if missing_types:
    print("以下细胞类型在数据中未找到:")
    print("\n".join(missing_types))

# 保存更新后的数据
adata.write("/hsfscqjf1/ST_CQ/P23Z28400N0255/zhangqian/prjPhD_PCA/result/1.2_merge/subtype/all_immune_sub.h5ad")

# 过滤掉未标记的细胞（immune_model == '0'）（可选）
# adata = adata[adata.obs['immune_model'] != '0'].copy()

import seaborn as sns
import matplotlib.pyplot as plt

# 计算细胞类型比例
cell_type_counts = adata.obs.groupby(['Source', 'immune_model']).size()
group_totals = adata.obs.groupby('Source').size()

# 修正比例计算：直接使用Series除法自动对齐索引
cell_type_proportions = cell_type_counts / group_totals

# 转换数据格式
cell_type_proportions_df = cell_type_proportions.reset_index()
cell_type_proportions_df.columns = ['Source', 'immune_model', 'Proportion']
pivot_df = cell_type_proportions_df.pivot_table(
    index='Source', 
    columns='immune_model', 
    values='Proportion', 
    fill_value=0
)

# 按 Source 排序（确保顺序正确）
pivot_df = pivot_df.loc[sorted(pivot_df.index.unique())]

# 设置绘图风格
sns.set_theme(style="whitegrid")
plt.figure(figsize=(10, 6))

# 创建堆叠柱状图
ax = pivot_df.plot.bar(
    stacked=True,
    width=0.8,
    colormap='tab20',  # 使用丰富的颜色映射
    edgecolor='black',
    linewidth=0.5
)

# 设置图形属性
ax.set_title('Cell Type Proportions by Source', fontsize=14, pad=20)
ax.set_xlabel('Source', fontsize=12)
ax.set_ylabel('Proportion', fontsize=12)
ax.tick_params(axis='both', which='major', labelsize=10)
ax.legend(
    title='Immune Model',
    bbox_to_anchor=(1.05, 1),
    loc='upper left',
    frameon=False,
    fontsize=9
)

# 确保坐标轴标签清晰
ax.set_xticklabels(pivot_df.index, rotation=0)

# 添加数值标签（可选）
# for bars in ax.containers:
#     ax.bar_label(bars, label_type='center', fmt='%.2f', fontsize=8)

# 保存图形
plt.tight_layout()
plt.savefig('source_cluster.pdf', dpi=300, bbox_inches='tight')
plt.close()