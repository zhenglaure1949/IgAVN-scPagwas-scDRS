import os
import numpy as np
import pandas as pd
import anndata as ad
from statsmodels.stats.multitest import multipletests

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
PROC = os.path.join(BASE, "data", "processed")
RAW = os.path.join(BASE, "data", "raw")
RES = os.path.join(BASE, "results")
SUMM = os.path.join(RES, "summary")
os.makedirs(SUMM, exist_ok=True)

TRAITS = {
    "D3_ALLERGPURPURA": "IgAV (Allergic Purpura)",
    "N14_HENOCHSCHONLEIN_NEPHRITIS": "IgAVN (HSP Nephritis)",
    "N14_IGA_NEPHROPATHY": "IgAN (IgA Nephropathy)",
}

# 1. Extract exact KPMP UMAP coordinates for pilot barcodes
umap_csv = os.path.join(PROC, "kpmp_pilot_umap.csv")
meta = pd.read_csv(os.path.join(PROC, "kpmp_pilot_metadata.csv"), index_col=0)
meta["celltype_clean"] = meta["subclass.l2"].astype(str).str.replace(r"[/_ ]+", "-", regex=True)

if not os.path.exists(umap_csv):
    print("Extracting UMAPs from raw KPMP h5ad...")
    raw_adata = ad.read_h5ad(os.path.join(RAW, "kpmp_scRNA_adult_kidney_v1.h5ad"), backed="r")
    obs_names = raw_adata.obs_names.to_numpy()
    idx_map = {bc: i for i, bc in enumerate(obs_names)}
    pilot_idx = [idx_map[bc] for bc in meta.index]
    # Check available umap layers
    u1 = np.asarray(raw_adata.obsm["X_umap1"])[pilot_idx]
    u2 = np.asarray(raw_adata.obsm["X_umap2"])[pilot_idx]
    umap_df = pd.DataFrame({
        "umap1_1": u1[:, 0], "umap1_2": u1[:, 1],
        "umap2_1": u2[:, 0], "umap2_2": u2[:, 1],
    }, index=meta.index)
    umap_df.to_csv(umap_csv)
    print("Saved:", umap_csv, umap_df.shape)
else:
    umap_df = pd.read_csv(umap_csv, index_col=0)

# 2. Load KEGG gene sets
kegg_df = pd.read_csv(os.path.join(PROC, "kegg_pathway_genes.tsv"), sep="\t")
kegg_genes_map = {row["pathway_id"]: set(str(row["all_genes"]).split(",")) for _, row in kegg_df.iterrows()}

# 3. Combine per-cell, per-celltype Merged_p, Bootstrap_p, PCC, and MP across all 3 traits
cell_master = meta.join(umap_df)
merged_list = []
boot_list = []
pcc_dict = {}
mp_top_list = []
l1_summary_list = []
l2_summary_list = []
disease_summary_list = []

for trait, label in TRAITS.items():
    tdir = os.path.join(RES, f"scpagwas_{trait}")
    sc = pd.read_csv(os.path.join(tdir, f"{trait}_singlecell_scPagwas_score_pvalue.Result.csv"), index_col=0)
    sc = sc.loc[meta.index]
    cell_master[f"{trait}_TRS"] = sc["scPagwas.TRS.Score"]
    cell_master[f"{trait}_gPAS"] = sc["scPagwas.gPAS.score"]
    cell_master[f"{trait}_p"] = sc["Random_Correct_BG_p"]
    cell_master[f"{trait}_fdr"] = sc["Random_Correct_BG_adjp"]
    cell_master[f"{trait}_z"] = sc["Random_Correct_BG_z"]

    # Merged celltype pvalue
    mc = pd.read_csv(os.path.join(tdir, f"{trait}_Merged_celltype_pvalue.csv"))
    mc = mc[["celltype", "pvalue"]].copy()
    _, mc["fdr"], _, _ = multipletests(mc["pvalue"].values, method="fdr_bh")
    mc["trait"] = trait
    mc["trait_label"] = label
    merged_list.append(mc)

    # Bootstrap regression
    bt = pd.read_csv(os.path.join(tdir, f"{trait}_celltypes_bootstrap_results.csv"))
    bt = bt[bt["annotation"] != "Intercept"].copy()
    _, bt["bp_fdr"], _, _ = multipletests(bt["bp_value"].values, method="fdr_bh")
    bt["trait"] = trait
    bt["trait_label"] = label
    boot_list.append(bt)

    # Gene PCC
    pcc = pd.read_csv(os.path.join(tdir, f"{trait}_gene_PCC.csv"), index_col=0)
    pcc_dict[trait] = pcc
    top1000 = pcc.sort_values(["weight_pcc", "PCC"], ascending=[False, False]).head(1000).index.tolist()
    top200 = pcc.sort_values(["weight_pcc", "PCC"], ascending=[False, False]).head(200)
    top200.to_csv(os.path.join(SUMM, f"{trait}_top200_PCC_genes.csv"))

    # MP celltype pathways
    mp = pd.read_csv(os.path.join(tdir, f"{trait}_MP_celltype_pvalue.Result.csv"))
    mp["trait"] = trait
    mp["top1000_overlap"] = mp["gene"].apply(
        lambda pid: len(kegg_genes_map.get(pid, set()) & set(top1000))
    )
    mp["pathway_size"] = mp["gene"].apply(lambda pid: len(kegg_genes_map.get(pid, set())))
    mp["sample_genes"] = mp["gene"].apply(
        lambda pid: ",".join(sorted(list(kegg_genes_map.get(pid, set()) & set(top1000)))[:10])
    )
    mp_top = mp.sort_values(["p_val_adj", "avg_log2FC"], ascending=[True, False]).groupby("cluster").head(5)
    mp_top_list.append(mp_top)

    # Stratifications
    df_t = meta.join(sc)
    l1 = df_t.groupby("subclass.l1").agg(
        n_cells=("Random_Correct_BG_z", "size"),
        mean_z=("Random_Correct_BG_z", "mean"),
        median_z=("Random_Correct_BG_z", "median"),
        mean_trs=("scPagwas.TRS.Score", "mean"),
        n_p05=("Random_Correct_BG_p", lambda x: int((x < 0.05).sum())),
        pct_p05=("Random_Correct_BG_p", lambda x: 100.0 * (x < 0.05).mean()),
        n_fdr05=("Random_Correct_BG_adjp", lambda x: int((x < 0.05).sum())),
        pct_fdr05=("Random_Correct_BG_adjp", lambda x: 100.0 * (x < 0.05).mean()),
    ).reset_index()
    l1["trait"] = trait
    l1_summary_list.append(l1)

    l2 = df_t.groupby(["subclass.l1", "subclass.l2", "celltype_clean"]).agg(
        n_cells=("Random_Correct_BG_z", "size"),
        mean_z=("Random_Correct_BG_z", "mean"),
        mean_trs=("scPagwas.TRS.Score", "mean"),
        n_p05=("Random_Correct_BG_p", lambda x: int((x < 0.05).sum())),
        pct_p05=("Random_Correct_BG_p", lambda x: 100.0 * (x < 0.05).mean()),
        n_fdr05=("Random_Correct_BG_adjp", lambda x: int((x < 0.05).sum())),
        pct_fdr05=("Random_Correct_BG_adjp", lambda x: 100.0 * (x < 0.05).mean()),
    ).reset_index()
    l2["trait"] = trait
    l2 = l2.merge(mc[["celltype", "pvalue", "fdr"]].rename(columns={"celltype": "celltype_clean", "pvalue": "merged_p", "fdr": "merged_fdr"}), on="celltype_clean", how="left")
    l2 = l2.merge(bt[["annotation", "bootstrap_estimate", "bt_value", "bp_value", "bp_fdr", "CI_lo", "CI_hi"]].rename(columns={"annotation": "celltype_clean"}), on="celltype_clean", how="left")
    l2_summary_list.append(l2)

    dis = df_t.groupby(["subclass.l1", "disease"]).agg(
        n_cells=("Random_Correct_BG_z", "size"),
        mean_z=("Random_Correct_BG_z", "mean"),
        pct_p05=("Random_Correct_BG_p", lambda x: 100.0 * (x < 0.05).mean()),
        pct_fdr05=("Random_Correct_BG_adjp", lambda x: 100.0 * (x < 0.05).mean()),
    ).reset_index()
    dis["trait"] = trait
    disease_summary_list.append(dis)

cell_master.to_csv(os.path.join(SUMM, "kpmp_pilot_all_traits_singlecell.csv"))
pd.concat(merged_list, ignore_index=True).to_csv(os.path.join(SUMM, "all_traits_merged_celltype_pvalue.csv"), index=False)
pd.concat(boot_list, ignore_index=True).to_csv(os.path.join(SUMM, "all_traits_bootstrap_results.csv"), index=False)
l1_all = pd.concat(l1_summary_list, ignore_index=True)
l1_all.to_csv(os.path.join(SUMM, "all_traits_subclass_l1_summary.csv"), index=False)
l2_all = pd.concat(l2_summary_list, ignore_index=True)
l2_all.to_csv(os.path.join(SUMM, "all_traits_subclass_l2_master.csv"), index=False)
pd.concat(disease_summary_list, ignore_index=True).to_csv(os.path.join(SUMM, "all_traits_disease_stratified.csv"), index=False)
pd.concat(mp_top_list, ignore_index=True).to_csv(os.path.join(SUMM, "all_traits_top_MP_by_cluster.csv"), index=False)

# Cross-trait gene overlap (top 1000 weighted PCC genes & FDR<0.05 PCC genes)
top1k_sets = {
    t: set(pcc_dict[t].sort_values(["weight_pcc", "PCC"], ascending=[False, False]).head(1000).index)
    for t in TRAITS
}
sig_pcc_sets = {
    t: set(pcc_dict[t][(pcc_dict[t]["adj_pvalue"] < 0.05) & (pcc_dict[t]["PCC"] > 0)].index)
    for t in TRAITS
}
print("\n=== Top-1000 Trait-Relevant Gene Overlaps ===")
t_keys = list(TRAITS.keys())
for i in range(len(t_keys)):
    for j in range(i + 1, len(t_keys)):
        t1, t2 = t_keys[i], t_keys[j]
        ov = sorted(list(top1k_sets[t1] & top1k_sets[t2]))
        print(f"Top-1000 overlap {t1} vs {t2}: {len(ov)} genes")
triple_ov = sorted(list(top1k_sets[t_keys[0]] & top1k_sets[t_keys[1]] & top1k_sets[t_keys[2]]))
print("Triple overlap (top 1000):", len(triple_ov), "genes:", triple_ov[:20])

# Specific IgAVN vs IgAN / IgAV overlaps & unique genes (rank in IgAVN vs IgAN)
igavn_top200 = pcc_dict["N14_HENOCHSCHONLEIN_NEPHRITIS"].sort_values(["weight_pcc", "PCC"], ascending=[False, False]).head(200)
iga_top1k = top1k_sets["N14_IGA_NEPHROPATHY"]
igav_top1k = top1k_sets["D3_ALLERGPURPURA"]
igavn_only_top200 = [g for g in igavn_top200.index if g not in iga_top1k and g not in igav_top1k]
print(f"IgAVN Top-200 genes NOT in IgAN/IgAV Top-1000 ({len(igavn_only_top200)}):", igavn_only_top200[:30])
igavn_igav_shared = [g for g in igavn_top200.index if g in igav_top1k and g not in iga_top1k]
print(f"IgAVN Top-200 shared with IgAV ONLY ({len(igavn_igav_shared)}):", igavn_igav_shared[:20])
igavn_igan_shared = [g for g in igavn_top200.index if g in iga_top1k and g not in igav_top1k]
print(f"IgAVN Top-200 shared with IgAN ONLY ({len(igavn_igan_shared)}):", igavn_igan_shared[:20])

# Cell-type correlation across traits
piv_z = l2_all.pivot(index="celltype_clean", columns="trait", values="mean_z")
print("\n=== Cross-trait Mean Z-score Correlation across 57 Renal Cell Subtypes ===")
print(piv_z.corr().round(4))

piv_bp = l2_all.pivot(index="celltype_clean", columns="trait", values="bt_value")
print("\n=== Cross-trait Bootstrap t-value Correlation across 57 Renal Cell Subtypes ===")
print(piv_bp.corr().round(4))

print("\nALL SUMMARY TABLES GENERATED SUCCESSFULLY!")
