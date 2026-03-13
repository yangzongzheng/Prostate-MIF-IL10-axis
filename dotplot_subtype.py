import scanpy as sc
import anndata as ad
import harmonypy as hm
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os

os.chdir("/data/User/yangzongzheng/project/PCa_public/Results/celltype/marker_gene/")

adata = sc.read_h5ad('/data/User/yangzongzheng/project/PCa_public/data/immune_umap.h5ad')

marker_genes = {
    # "Myeloid":      ["CD34", "CD38", "CD14", "TNF", "TCF7L2", "LYN", "CCL20", "CCL3L1", "CD1C", "CD1E", "CCL22", "CCL5", "FABP5", "SPP1", "IRF8", "LAMP3", "CLEC4C", "IL3RA", "LILRA4", "GZMB", "IRF7", "NRP1", "RNASE2", "IL3RA", "CD207", "ITGAX","MMP9", "SPP1", "CTSK", "ACP5", "CKB", "RAB13", "MPO", "ELANE", "FCGR3B"],
    # "T/NK":         ["CD7", "CD3D", "CD3E", "CD4", "CD8A", "CD8B", "IL7R", "SELL", "CCR7", "TCF7", "CD69", "GZMB", "GZMK", "KLRC1", "KLRG1", "FOXP3", "IL2RA", "CTLA4", "IKZF2", "TIGIT", "LAYN", "CCL20", "CCR6", "FCGR3A", "NKG7", "KLRD1", "TBX21"],
    # "B/Plasma":     ["CD19", "IGHD", "MZB1", "MS4A1", "FCRL1", "IGHM", "STMN1", "MKI67", "HMGB2", "SSR4", "SEC11C", "IL4R", "CD27", "CD9", "CCL3", "IGHG1", "IGHG2", "IGHG3", "IGHG4", "SLAMF7", "ITGB1", "BCL11A", "IRF4","FNDC3B", "PRDM1", "IGKC", "JCHAIN", "XBP1", "PRDM1", "PAX5"]
    "group_1":['CD34',"CLEC4C", "IL3RA", "LILRA4", "GZMB", "IRF7",'IRF8', "IL3RA","BCL11A", "IRF4",'SELL', "HMGB2","MKI67","MPO", "ELANE"],
    "group_2":["CD38","IKZF2","STMN1","PAX5","FCRL1", "IKZF2","IL4R","TCF7","KLRG1","NKG7","KLRD1","TBX21"],
    "group_3":["CCR7","MS4A1","CD19","IGHM","CXCR5","CXCR4","CD74"],
    "group_4":['CPA3', 'KIT','TPSAB1', 'TPSB2',"KLRC1","FOXP3", "IL2RA", "CTLA4", "TIGIT", "LAYN", "CCR6","GZMK"],
    "group_5":["CD68","ITGB1","CD14","CCL3","FABP5", "SPP1","NRP1"," CD207","ITGAX","MMP9", "SPP1", "CTSK", "ACP5", "RAB13","CCL3L1","CD86","CD1C", "CD1E"],
    "group_6":["CKB","FCGR3A","TCF7L2", "LYN","CCL20","MZB1","SSR4", "SEC11C", "CD27","IGHG1", "IGHG2", "IGHG3", "IGHG4", "SLAMF7","JCHAIN", "XBP1","MIF"]
}
# 检查和过滤 marker_genes
filtered_marker_genes = {}
for subtype, genes in marker_genes.items():
    # 只保留存在于 adata.var_names 的基因
    filtered_genes = [gene for gene in genes if gene in adata.var_names]
    if filtered_genes:  # 确保有基因保留下来
        filtered_marker_genes[subtype] = filtered_genes

# 打印过滤后的 marker_genes
print("过滤后的 marker_genes:")
for subtype, genes in filtered_marker_genes.items():
    print(f"{subtype}: {genes}")

# 如果想要保存过滤后的 marker_genes 以便之后使用
marker_genes = filtered_marker_genes
# 设置 subtype 的顺序
desired_order = [
    "C0_Early_Myeloid", "C6_ProgenitorB_CD34", "C1_pDC_CLEC4C", "C2_Neutro_MPO", "C8_Marco_ILR2",
    "C3_PrecursorB_CD19", "C0_MatureB_FCRL3", "C2_CD4_NaiveT_SELL", "C3_CD8_CTL_KLRG1", "NK",
    "C2_ActivatedB_CD69", "C1_ILB_GPR183", "C5_ActivatedB_CD86",
    "Mast", "C0_CD8_CTL_KLRC1", "C5_CD4_Treg_FOXP3", "C1_CD4_Th17_IL17A", "C4_CD8_CTL_GZMK",
    "C5_DC_CLEC9A", "C10_Osteoclasts_ACP5", "C4_Marco_TNF", "C7_Langerhans_CD207",
    "C3_Mono_FCGR3A", "C9_Marco_IL1B", "C4_PlasmaB_MZB1", "C6_DC_CCR7"
]
adata.obs['subtype'] = pd.Categorical(adata.obs['subtype'], categories=desired_order, ordered=True)
sc.pl.dotplot(adata, marker_genes, groupby="subtype", standard_scale="var", save="subtype.pdf")
