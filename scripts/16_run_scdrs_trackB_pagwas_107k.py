import gc
import os
import time
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scdrs
from statsmodels.stats.multitest import multipletests

t0 = time.time()
BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
RAW = os.path.join(BASE, "data", "raw")
RES = os.path.join(BASE, "results")
OUT = os.path.join(RES, "scdrs_full_107k")
os.makedirs(OUT, exist_ok=True)

print("=== Loading full KPMP Adult Kidney h5ad (107,344 cells) for Track B Covariate-Adjusted Replication ===")
adata = ad.read_h5ad(os.path.join(RAW, "kpmp_scRNA_adult_kidney_v1.h5ad"))
adata.obs["celltype_clean"] = adata.obs["subclass.l2"].astype(str).str.replace(r"[/_ ]+", "-", regex=True)
adata.obs["subclass.l1"] = adata.obs["subclass.l1"].astype(str)
adata.obs["disease"] = adata.obs["disease"].astype(str)

order_idx = np.argsort(-adata.var["vst.mean"].fillna(0).values)
adata = adata[:, order_idx].copy()
symbols = adata.var["feature_name"].astype(str).values
_, keep_first = np.unique(symbols, return_index=True)
keep_mask = np.zeros(adata.n_vars, dtype=bool)
keep_mask[keep_first] = True
adata = adata[:, keep_mask].copy()
adata.var_names = adata.var["feature_name"].astype(str).values
adata.var_names_make_unique()

sc.pp.neighbors(adata, use_rep="X_harmony", n_neighbors=15)

cov_df = pd.DataFrame({"const": 1.0}, index=adata.obs_names)
cov_df["log1p_nCount"] = np.log1p(adata.obs["nCount_RNA"].astype(float).values)
cov_df["nFeature_RNA"] = adata.obs["nFeature_RNA"].astype(float).values
cov_df["percent_mt"] = adata.obs["percent.mt"].astype(float).values
sex_vals = adata.obs["sex"].astype(str).values
for sv in sorted(np.unique(sex_vals))[1:]:
    cov_df[f"sex_{sv}"] = (sex_vals == sv).astype(float)

scdrs.preprocess(
    adata,
    cov=cov_df,
    adj_prop="celltype_clean",
    n_mean_bin=20,
    n_var_bin=20,
    copy=False,
)
print(f"Preprocess done in {time.time() - t0:.1f}s")

traits = ["D3_ALLERGPURPURA", "N14_HENOCHSCHONLEIN_NEPHRITIS", "N14_IGA_NEPHROPATHY"]
adata_genes = set(adata.var_names)

all_l1, all_l2, all_dis = [], [], []
cell_summ = pd.DataFrame(index=adata.obs_names)

for tr in traits:
    pcc = pd.read_csv(os.path.join(RES, f"scpagwas_{tr}", f"{tr}_gene_PCC.csv"), index_col=0)
    pcc = pcc.loc[pcc.index.isin(adata_genes)].sort_values(["weight_pcc", "PCC"], ascending=[False, False]).head(1000)
    # Use capped finite positive PCC as gene weight (since top gene has weight_pcc=Inf)
    gene_list = pcc.index.tolist()
    gene_weight = np.maximum(pcc["PCC"].values, 1e-4).tolist()

    tag = f"{tr}__PagwasTop1000"
    print(f"\n=== Scoring Track B scDRS on 107,344 cells: {tag} ===")
    t1 = time.time()
    df_res = scdrs.score_cell(
        data=adata,
        gene_list=gene_list,
        gene_weight=gene_weight,
        ctrl_match_key="mean_var",
        n_ctrl=1000,
        n_genebin=200,
        weight_opt="vs",
        copy=False,
        return_ctrl_raw_score=False,
        return_ctrl_norm_score=True,
        random_seed=0,
        verbose=False,
    )
    _, fdr, _, _ = multipletests(df_res["pval"].values, method="fdr_bh")
    df_res["fdr"] = fdr
    print(
        f"  Done in {time.time() - t1:.1f}s | p<0.05: {(df_res['pval']<0.05).sum():,} "
        f"({100*(df_res['pval']<0.05).mean():.2f}%) | FDR<0.05: {(fdr<0.05).sum():,} "
        f"({100*(fdr<0.05).mean():.2f}%)"
    )

    cell_summ[f"{tr}_norm_score"] = df_res["norm_score"].values
    cell_summ[f"{tr}_pval"] = df_res["pval"].values
    cell_summ[f"{tr}_fdr"] = fdr

    dict_grp = scdrs.method.downstream_group_analysis(
        adata=adata,
        df_full_score=df_res,
        group_cols=["subclass.l1", "celltype_clean", "disease"],
        fdr_thresholds=[0.05, 0.1, 0.2],
    )
    for key, store in [("subclass.l1", all_l1), ("celltype_clean", all_l2), ("disease", all_dis)]:
        g = dict_grp[key].copy()
        g["trait"] = tr
        _, g["assoc_fdr"], _, _ = multipletests(g["assoc_mcp"].values, method="fdr_bh")
        store.append(g.reset_index().rename(columns={"index": "group"}))

    print("  Top 8 subclass.l1:")
    print(dict_grp["subclass.l1"].sort_values("assoc_mcp")[["n_cell", "assoc_mcp", "assoc_mcz", "hetero_mcp", "n_fdr_0.05", "n_fdr_0.1"]].head(8))
    print("  Top 12 celltype_clean:")
    print(dict_grp["celltype_clean"].sort_values("assoc_mcp")[["n_cell", "assoc_mcp", "assoc_mcz", "hetero_mcp", "n_fdr_0.05", "n_fdr_0.1"]].head(12))

    del df_res
    gc.collect()

pd.concat(all_l1, ignore_index=True).to_csv(os.path.join(OUT, "scdrs_trackB_subclass_l1.csv"), index=False)
pd.concat(all_l2, ignore_index=True).to_csv(os.path.join(OUT, "scdrs_trackB_subclass_l2.csv"), index=False)
pd.concat(all_dis, ignore_index=True).to_csv(os.path.join(OUT, "scdrs_trackB_disease.csv"), index=False)
cell_summ.to_csv(os.path.join(OUT, "scdrs_trackB_cell_summary.csv.gz"), compression="gzip")
print(f"\n=== Track B 107k Replication COMPLETE in {(time.time() - t0)/60:.2f} mins ===")
