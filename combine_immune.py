import scanpy as sc
adata0 = sc.read_h5ad('/data/User/yangzongzheng/project/PCa_public/data/PCa_umap.h5ad')

# 筛选出 cell_type 为 'B' 或 'Plasma' 的细胞
adata0 = adata0[adata0.obs['cell_type']=='Mast']
adata0.obs['subtype'] = 'Unknown'
adata0.obs.loc[adata0.obs['cell_type'] == 'Mast', 'subtype'] = 'Mast'

# 读取 .h5ad 文件
adata1 = sc.read('/data/User/yangzongzheng/project/PCa_public/data/B_Plasma_umap.h5ad')
adata2 = sc.read('/data/User/yangzongzheng/project/PCa_public/data/T_NK_umap.h5ad')
adata3 = sc.read('/data/User/yangzongzheng/project/PCa_public/data/Myeloid_umap.h5ad')

# # 将各对象中的免疫亚型信息统一存入 'immune_type' 字段
# adata0.obs['immune_type'] = adata0.obs['cell_type']
# adata1.obs['immune_type'] = adata1.obs['Bcell_type']
# adata2.obs['immune_type'] = adata2.obs['T_cell_type']
# adata3.obs['immune_type'] = adata3.obs['Myeloid_type']

# # 删除原始细胞类型信息
# adata1.obs.drop(columns=['Bcell_type'], inplace=True)
# adata2.obs.drop(columns=['T_cell_type'], inplace=True)
# adata3.obs.drop(columns=['Myeloid_type'], inplace=True)

# 合并单细胞数据
adata = adata0.concatenate([adata1, adata2, adata3], join='outer')
print(adata.obs['immune_type'])

# 可选：检查合并后的数据
print(adata)

adata.write("/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5ad")

adata = sc.read_h5ad('/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5ad')

# 1. 定义 subtype -> immune_group 的映射字典
subtype_to_group = {
    # 组 1
    "C0_Early_Myeloid":      1,
    "C6_ProgenitorB_CD34":   1,
    "C1_pDC_CLEC4C":         1,
    "C2_Neutro_MPO":         1,
    "C8_Marco_ILR2":         1,

    # 组 2
    "C3_PrecursorB_CD19":    2,
    "C0_MatureB_FCRL3":      2,
    "C2_CD4_NaiveT_SELL":    2,
    "C3_CD8_CTL_KLRG1":      2,
    "NK":                    2,

    # 组 3
    "C2_ActivatedB_CD69":    3,
    "C1_ILB_GPR183":         3,
    "C5_ActivatedB_CD86":    3,

    # 组 4
    "Mast":                  4,
    "C0_CD8_CTL_KLRC1":      4,
    "C5_CD4_Treg_FOXP3":     4,
    "C1_CD4_Th17_IL17A":     4,
    "C4_CD8_CTL_GZMK":       4,

    # 组 5
    "C5_DC_CLEC9A":          5,
    "C10_Osteoclasts_ACP5":  5,
    "C4_Marco_TNF":          5,
    "C7_Langerhans_CD207":   5,

    # 组 6
    "C3_Mono_FCGR3A":        6,
    "C9_Marco_IL1B":         6,
    "C4_PlasmaB_MZB1":       6,
    "C6_DC_CCR7":            6,
}

# 2. 应用映射，将 group 编号赋给 immune_group
adata.obs['immune_group'] = (
    adata.obs['subtype']
        .map(subtype_to_group)      # 根据字典映射到对应的组号
        .fillna(0)                  # 如果有未匹配到的 subtype，可填 0 或 NA
        .astype(int)                # 转成整数类型（可选）
)

# 3. 检查结果
print(adata.obs[['subtype', 'immune_group']].value_counts())

os.chdir("/data/User/yangzongzheng/project/PCa_public/Results/celltype/B_Plasma/")
adata = sc.read('/data/User/yangzongzheng/project/PCa_public/data/B_Plasma_umap.h5ad')
os.chdir("/data/User/yangzongzheng/project/PCa_public/Results/celltype/T_NK/")
adata = sc.read('/data/User/yangzongzheng/project/PCa_public/data/T_NK_umap.h5ad')
os.chdir("/data/User/yangzongzheng/project/PCa_public/Results/celltype/Myeloid/")
adata = sc.read('/data/User/yangzongzheng/project/PCa_public/data/Myeloid_all_umap.h5ad')
os.chdir("/data/User/yangzongzheng/project/PCa_public/Results/celltype/PCA/")
adata = sc.read('/data/User/yangzongzheng/project/PCa_public/data/immune_pca_umap.h5ad')
os.chdir("/data/User/yangzongzheng/project/PCa_public/Results/celltype/all_umap/")
adata = sc.read_h5ad('/data/User/yangzongzheng/project/PCa_public/data/PCa_umap.h5ad')

Source_list = adata.obs['Source'].unique()

# 2. 计算全局坐标范围
coords = adata.obsm['X_umap']
x_min, x_max = coords[:,0].min(), coords[:,0].max()
y_min, y_max = coords[:,1].min(), coords[:,1].max()

# 3. 按子集绘制并统一坐标
for src in adata.obs['Source'].unique():
    mask = adata.obs['Source'] == src
    fig, ax = plt.subplots(figsize=(10,8))
    # 仅绘制子集点
    sc.pl.umap(
        adata[mask],
        color='cell_type',
        ax=ax,
        show=False,
        title=f'UMAP — Source = {src}'
    )
    # 统一尺度
    ax.set_xlim(x_min, x_max)   # 或者 ax.set_xbound(x_min, x_max) :contentReference[oaicite:5]{index=5}
    ax.set_ylim(y_min, y_max)   # 或者 ax.set_ybound(y_min, y_max) :contentReference[oaicite:6]{index=6}
    # 取出 scatter 对象，设置大小
    for coll in ax.collections:
        # coll.get_sizes() 会返回当前大小数组，下面统一替换为 30
        coll.set_sizes([30] * coll.get_offsets().shape[0])
    # 保存并关闭
    fig.savefig(f'UMAP_Source_{src}.pdf', dpi=300)
    plt.close(fig)

