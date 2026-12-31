import gc
import os
import time
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scdrs
from statsmodels.stats.multitest import multipletests

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
RAW = os.path.join(BASE, "data", "raw")
PROC = os.path.join(BASE, "data", "processed")
GS_DIR = os.path.join(PROC, "scdrs_genesets")
OUT = os.path.join(BASE, "results", "scdrs_full_107k")
os.makedirs(OUT, exist_ok=True)

t0 = time.time()
print("=== Step 1: Loading full KPMP Adult Kidney h5ad (107,344 cells) ===")
adata = ad.read_h5ad(os.path.join(RAW, "kpmp_scRNA_adult_kidney_v1.h5ad"))
print(f"Loaded raw h5ad in {time.time() - t0:.1f}s | shape = {adata.shape}")

# Keep clean metadata & Harmony/UMAP embeddings before symbol deduplication
adata.obs["celltype_clean"] = adata.obs["subclass.l2"].astype(str).str.replace(r"[/_ ]+", "-", regex=True)
adata.obs["subclass.l1"] = adata.obs["subclass.l1"].astype(str)
adata.obs["disease"] = adata.obs["disease"].astype(str)

# Map Ensembl var_names -> unique HGNC gene symbols (keep highest vst.mean for the ~13 duplicates)
if "vst.mean" in adata.var.columns:
    order_idx = np.argsort(-adata.var["vst.mean"].fillna(0).values)
else:
    order_idx = np.arange(adata.n_vars)
adata = adata[:, order_idx].copy()
symbols = adata.var["feature_name"].astype(str).values
_, keep_first = np.unique(symbols, return_index=True)
keep_mask = np.zeros(adata.n_vars, dtype=bool)
keep_mask[keep_first] = True
adata = adata[:, keep_mask].copy()
adata.var_names = adata.var["feature_name"].astype(str).values
adata.var_names_make_unique()
print(f"Deduplicated gene symbols: {adata.shape}")

# Build KNN connectivities on KPMP Harmony embedding for scDRS downstream group heterogeneity test
print("=== Step 2: Building KNN connectivities on X_harmony (107,344 cells) ===")
t1 = time.time()
sc.pp.neighbors(adata, use_rep="X_harmony", n_neighbors=15)
print(f"Built neighbors graph in {time.time() - t1:.1f}s")

# Covariates matrix (constant + technical sequencing depth/genes/mt + sex)
cov_df = pd.DataFrame({"const": 1.0}, index=adata.obs_names)
cov_df["log1p_nCount"] = np.log1p(adata.obs["nCount_RNA"].astype(float).values)
cov_df["nFeature_RNA"] = adata.obs["nFeature_RNA"].astype(float).values
cov_df["percent_mt"] = adata.obs["percent.mt"].astype(float).values
sex_vals = adata.obs["sex"].astype(str).values
uniq_sex = sorted(np.unique(sex_vals))
for sv in uniq_sex[1:]:
    cov_df[f"sex_{sv}"] = (sex_vals == sv).astype(float)

# Save cell metadata + UMAP2 coordinates once for downstream joining/plotting
meta_out = adata.obs[
    ["subclass.l1", "subclass.l2", "celltype_clean", "disease", "donor_id", "sex", "eGFR", "nCount_RNA", "nFeature_RNA", "percent.mt"]
].copy()
u2 = np.asarray(adata.obsm["X_umap2"])
meta_out["umap2_1"] = u2[:, 0]
meta_out["umap2_2"] = u2[:, 1]
meta_out.to_csv(os.path.join(OUT, "kpmp_full_107k_metadata_umap.csv"))
print("Saved full 107k metadata + UMAP.")

print("=== Step 3: Running scdrs.preprocess (implicit covariate correction + celltype adj_prop) ===")
t2 = time.time()
scdrs.preprocess(
    adata,
    cov=cov_df,
    adj_prop="celltype_clean",
    n_mean_bin=20,
    n_var_bin=20,
    copy=False,
)
print(f"scdrs.preprocess completed in {time.time() - t2:.1f}s")

# Load ACAT GWAS gene-level Z-scores and run scDRS across all 6 (trait x mode) sets
traits = ["D3_ALLERGPURPURA", "N14_HENOCHSCHONLEIN_NEPHRITIS", "N14_IGA_NEPHROPATHY"]
modes = ["nonMHC", "fullGenome"]
adata_genes = set(adata.var_names)

all_group_l1 = []
all_group_l2 = []
all_group_dis = []
cell_score_summary = pd.DataFrame(index=adata.obs_names)

for tr in traits:
    for mode in modes:
        tag = f"{tr}__{mode}"
        z_path = os.path.join(GS_DIR, f"{tr}_{mode}_acat_zscores.tsv")
        df_z = pd.read_csv(z_path, sep="\t")
        df_z = df_z[df_z["GENE"].isin(adata_genes) & np.isfinite(df_z["ZSTAT"]) & (df_z["ZSTAT"] > 0)].copy()
        df_z = df_z.sort_values("ZSTAT", ascending=False).head(1000).reset_index(drop=True)
        gene_list = df_z["GENE"].tolist()
        gene_weight = df_z["ZSTAT"].tolist()

        # Save exact .gs input table for reproducibility
        pd.DataFrame({
            "TRAIT": [tag],
            "GENESET": [",".join(f"{g}:{w:.4f}" for g, w in zip(gene_list, gene_weight))]
        }).to_csv(os.path.join(GS_DIR, f"{tag}_top1000.gs"), sep="\t", index=False)

        print(f"\n=== Scoring scDRS for {tag} ({len(gene_list)} genes, 1000 MC controls, 107,344 cells) ===")
        t3 = time.time()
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
            f"  Done in {time.time() - t3:.1f}s | p<0.05: {(df_res['pval'] < 0.05).sum():,} "
            f"({100 * (df_res['pval'] < 0.05).mean():.2f}%) | FDR<0.05: {(fdr < 0.05).sum():,} "
            f"({100 * (fdr < 0.05).mean():.2f}%) | FDR<0.10: {(fdr < 0.10).sum():,} "
            f"({100 * (fdr < 0.10).mean():.2f}%)"
        )

        # Save lightweight per-cell score (without 1000 control columns)
        lite = df_res[["raw_score", "norm_score", "mc_pval", "pval", "nlog10_pval", "zscore", "fdr"]].copy()
        lite.to_csv(os.path.join(OUT, f"{tag}_scdrs_cell_scores.csv.gz"), compression="gzip")

        cell_score_summary[f"{tag}_norm_score"] = df_res["norm_score"].values
        cell_score_summary[f"{tag}_pval"] = df_res["pval"].values
        cell_score_summary[f"{tag}_fdr"] = df_res["fdr"].values

        # Group-level Monte Carlo association + intra-group heterogeneity
        print("  Running scdrs.method.downstream_group_analysis (subclass.l1, celltype_clean, disease)...")
        dict_grp = scdrs.method.downstream_group_analysis(
            adata=adata,
            df_full_score=df_res,
            group_cols=["subclass.l1", "celltype_clean", "disease"],
            fdr_thresholds=[0.05, 0.1, 0.2],
        )

        g_l1 = dict_grp["subclass.l1"].copy()
        g_l1["trait"] = tr
        g_l1["mode"] = mode
        _, g_l1["assoc_fdr"], _, _ = multipletests(g_l1["assoc_mcp"].values, method="fdr_bh")
        all_group_l1.append(g_l1.reset_index().rename(columns={"index": "group"}))

        g_l2 = dict_grp["celltype_clean"].copy()
        g_l2["trait"] = tr
        g_l2["mode"] = mode
        _, g_l2["assoc_fdr"], _, _ = multipletests(g_l2["assoc_mcp"].values, method="fdr_bh")
        all_group_l2.append(g_l2.reset_index().rename(columns={"index": "group"}))

        g_dis = dict_grp["disease"].copy()
        g_dis["trait"] = tr
        g_dis["mode"] = mode
        all_group_dis.append(g_dis.reset_index().rename(columns={"index": "group"}))

        print("  Top 8 subclass.l1 by assoc_mcp:")
        print(g_l1.sort_values("assoc_mcp")[["n_cell", "assoc_mcp", "assoc_fdr", "hetero_mcp", "n_fdr_0.05", "n_fdr_0.1"]].head(8))
        print("  Top 10 celltype_clean by assoc_mcp:")
        print(g_l2.sort_values("assoc_mcp")[["n_cell", "assoc_mcp", "assoc_fdr", "hetero_mcp", "n_fdr_0.05", "n_fdr_0.1"]].head(10))

        del df_res
        gc.collect()

pd.concat(all_group_l1, ignore_index=True).to_csv(os.path.join(OUT, "scdrs_all_traits_subclass_l1.csv"), index=False)
pd.concat(all_group_l2, ignore_index=True).to_csv(os.path.join(OUT, "scdrs_all_traits_subclass_l2.csv"), index=False)
pd.concat(all_group_dis, ignore_index=True).to_csv(os.path.join(OUT, "scdrs_all_traits_disease.csv"), index=False)
cell_score_summary.to_csv(os.path.join(OUT, "scdrs_all_traits_cell_summary.csv.gz"), compression="gzip")

print(f"\n=== ALL 107,344-CELL scDRS VALIDATIONS COMPLETE in {(time.time() - t0)/60:.2f} mins ===")
