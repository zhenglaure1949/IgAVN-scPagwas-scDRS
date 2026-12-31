import os
import time
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from statsmodels.stats.multitest import multipletests

t0 = time.time()
BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
PROC = os.path.join(BASE, "data", "processed")
RAW = os.path.join(BASE, "data", "raw")
OUT = os.path.join(BASE, "results", "cellchat_lr")
os.makedirs(OUT, exist_ok=True)

# 1. Load OmniPath curated CellChatDB/CellPhoneDB LR pairs
lr_raw = pd.read_csv(os.path.join(RAW, "omnipath_lr_genesymbols_9606.tsv"), sep="\t", low_memory=False)
lr_sub = lr_raw[
    (lr_raw["is_directed"] == True)
    & lr_raw["sources"].astype(str).str.contains("CellChatDB|CellPhoneDB", regex=True)
].copy()
lr_sub = lr_sub.dropna(subset=["source_genesymbol", "target_genesymbol"])
lr_sub = lr_sub.drop_duplicates(subset=["source_genesymbol", "target_genesymbol"]).reset_index(drop=True)
print(f"Curated CellChatDB/CellPhoneDB directed LR pairs: {len(lr_sub)}")

# Parse subunits (complexes joined by '_')
lr_sub["lig_parts"] = lr_sub["source_genesymbol"].astype(str).apply(lambda s: s.split("_"))
lr_sub["rec_parts"] = lr_sub["target_genesymbol"].astype(str).apply(lambda s: s.split("_"))

# 2. Load KPMP pilot raw counts and normalize CP10K + log1p
adata = ad.read_h5ad(os.path.join(PROC, "kpmp_pilot_raw.h5ad"))
adata.obs["celltype_clean"] = adata.obs["subclass.l2"].astype(str).str.replace(r"[/_ ]+", "-", regex=True)

focus_clusters = [
    # IgAVN vascular/glomerular/stromal
    "VSMC-P", "dVSMC", "REN", "MC", "MyoF", "FIB", "EC-GC", "cycEC", "dEC-PTC", "POD", "PEC",
    # IgAV immune
    "MON", "ncMON", "cDC", "pDC", "MAC-M2", "NKT", "T-REG",
    # IgAN epithelial & plasma
    "CNT-IC-A", "IC-A", "PT-S3", "PL",
]
adata = adata[adata.obs["celltype_clean"].isin(focus_clusters)].copy()
print(f"Focus niche cells: {adata.n_obs} across {len(focus_clusters)} clusters")

# Normalize CP10K + log1p cleanly
X = adata.X.tocsr().astype(np.float64) if sp.issparse(adata.X) else sp.csr_matrix(adata.X, dtype=np.float64)
counts_per_cell = np.asarray(X.sum(axis=1)).ravel()
counts_per_cell[counts_per_cell == 0] = 1.0
scale = 1e4 / counts_per_cell
X = sp.diags(scale) @ X
X.data = np.log1p(X.data)

# Keep only LR genes present in adata
adata_genes = set(adata.var_names)
lr_sub = lr_sub[
    lr_sub["lig_parts"].apply(lambda ps: all(g in adata_genes for g in ps))
    & lr_sub["rec_parts"].apply(lambda ps: all(g in adata_genes for g in ps))
].reset_index(drop=True)
print(f"LR pairs fully expressed in KPMP gene set: {len(lr_sub)}")

all_lr_genes = sorted({g for ps in lr_sub["lig_parts"] for g in ps} | {g for ps in lr_sub["rec_parts"] for g in ps})
gene_to_idx = {g: i for i, g in enumerate(adata.var_names)}
col_indices = [gene_to_idx[g] for g in all_lr_genes]
X_lr = X[:, col_indices].toarray()  # (n_cells, n_lr_genes) — very compact!
lr_gene_pos = {g: i for i, g in enumerate(all_lr_genes)}

# 3. Precompute cluster means and detection fractions
clusters = focus_clusters
cl_codes = pd.Categorical(adata.obs["celltype_clean"], categories=clusters).codes
K = len(clusters)
n_cells = len(cl_codes)
Z = sp.csr_matrix((np.ones(n_cells), (np.arange(n_cells), cl_codes)), shape=(n_cells, K))
cl_sizes = np.asarray(Z.sum(axis=0)).ravel()

mean_mat = (Z.T @ X_lr) / cl_sizes[:, None]         # (K, G)
pct_mat = (Z.T @ (X_lr > 0).astype(np.float64)) / cl_sizes[:, None]  # (K, G)

# Filter LR pairs to those with pct >= 0.10 in >=1 cluster for BOTH ligand and receptor
lig_idx_list = [[lr_gene_pos[g] for g in ps] for ps in lr_sub["lig_parts"]]
rec_idx_list = [[lr_gene_pos[g] for g in ps] for ps in lr_sub["rec_parts"]]

def calc_complex_matrices(m_mat, p_mat):
    n_pairs = len(lig_idx_list)
    L_m = np.zeros((K, n_pairs), dtype=np.float64)
    R_m = np.zeros((K, n_pairs), dtype=np.float64)
    L_p = np.zeros((K, n_pairs), dtype=np.float64)
    R_p = np.zeros((K, n_pairs), dtype=np.float64)
    for idx_p, (lp, rp) in enumerate(zip(lig_idx_list, rec_idx_list)):
        L_m[:, idx_p] = m_mat[:, lp].min(axis=1) if len(lp) > 1 else m_mat[:, lp[0]]
        R_m[:, idx_p] = m_mat[:, rp].min(axis=1) if len(rp) > 1 else m_mat[:, rp[0]]
        L_p[:, idx_p] = p_mat[:, lp].min(axis=1) if len(lp) > 1 else p_mat[:, lp[0]]
        R_p[:, idx_p] = p_mat[:, rp].min(axis=1) if len(rp) > 1 else p_mat[:, rp[0]]
    return L_m, R_m, L_p, R_p

L_mean, R_mean, L_pct, R_pct = calc_complex_matrices(mean_mat, pct_mat)
active_mask = (L_pct.max(axis=0) >= 0.10) & (R_pct.max(axis=0) >= 0.10)
lr_active = lr_sub[active_mask].reset_index(drop=True)
L_mean, R_mean = L_mean[:, active_mask], R_mean[:, active_mask]
L_pct, R_pct = L_pct[:, active_mask], R_pct[:, active_mask]
lig_idx_act = [lig_idx_list[i] for i, m in enumerate(active_mask) if m]
rec_idx_act = [rec_idx_list[i] for i, m in enumerate(active_mask) if m]
P = len(lr_active)
print(f"Active expressed LR pairs (>=10% in >=1 cluster): {P}")

# Observed sender (i) x receiver (j) x pair (p)
# Keep candidate (i, j, p) where BOTH sender pct >= 0.10 and receiver pct >= 0.10
valid_3d = (L_pct[:, None, :] >= 0.10) & (R_pct[None, :, :] >= 0.10)
cand_i, cand_j, cand_p = np.where(valid_3d)
n_cand = len(cand_i)
print(f"Candidate (sender x receiver x LR) links with >=10% expression in both: {n_cand:,}")

obs_mean_score = 0.5 * (L_mean[cand_i, cand_p] + R_mean[cand_j, cand_p])
obs_prod_score = L_mean[cand_i, cand_p] * R_mean[cand_j, cand_p]

# 4. Run 1,000 Cell-Label Permutations cleanly in vectorized NumPy
n_perm = 1000
rng = np.random.default_rng(42)
ge_count = np.zeros(n_cand, dtype=np.int32)

# Pre-split simple vs complex indices for ultra-fast evaluation inside loop
lig_single_mask = np.array([len(x) == 1 for x in lig_idx_act])
rec_single_mask = np.array([len(x) == 1 for x in rec_idx_act])
lig_single_g = np.array([x[0] for x in np.array(lig_idx_act, dtype=object)[lig_single_mask]], dtype=int)
rec_single_g = np.array([x[0] for x in np.array(rec_idx_act, dtype=object)[rec_single_mask]], dtype=int)
lig_cpx_idx = [i for i, m in enumerate(lig_single_mask) if not m]
rec_cpx_idx = [i for i, m in enumerate(rec_single_mask) if not m]

print("Running 1,000 cell-label permutations...")
t_p = time.time()
L_perm = np.zeros((K, P), dtype=np.float64)
R_perm = np.zeros((K, P), dtype=np.float64)
for b in range(n_perm):
    perm_codes = rng.permutation(cl_codes)
    Zp = sp.csr_matrix((np.ones(n_cells), (np.arange(n_cells), perm_codes)), shape=(n_cells, K))
    pm = (Zp.T @ X_lr) / cl_sizes[:, None]
    L_perm[:, lig_single_mask] = pm[:, lig_single_g]
    R_perm[:, rec_single_mask] = pm[:, rec_single_g]
    for ip in lig_cpx_idx:
        L_perm[:, ip] = pm[:, lig_idx_act[ip]].min(axis=1)
    for ip in rec_cpx_idx:
        R_perm[:, ip] = pm[:, rec_idx_act[ip]].min(axis=1)
    s_perm = 0.5 * (L_perm[cand_i, cand_p] + R_perm[cand_j, cand_p])
    ge_count += (s_perm >= obs_mean_score)
print(f"Permutations finished in {time.time() - t_p:.1f}s")

pval = (1.0 + ge_count) / (1.0 + n_perm)
_, fdr, _, _ = multipletests(pval, method="fdr_bh")

# 5. Annotate with scPagwas Top-1000 trait driver genes
trait_top1k = {}
for tr, short in [("D3_ALLERGPURPURA", "IgAV"), ("N14_HENOCHSCHONLEIN_NEPHRITIS", "IgAVN"), ("N14_IGA_NEPHROPATHY", "IgAN")]:
    pcc = pd.read_csv(os.path.join(BASE, "results", f"scpagwas_{tr}", f"{tr}_gene_PCC.csv"), index_col=0)
    trait_top1k[short] = set(pcc.sort_values(["weight_pcc", "PCC"], ascending=[False, False]).head(1000).index)

# Check if ligand or receptor subunits intersect trait Top-1000
def hits_trait(row, short):
    gs = set(row["source_genesymbol"].split("_")) | set(row["target_genesymbol"].split("_"))
    return ",".join(sorted(gs & trait_top1k[short]))

res_df = pd.DataFrame({
    "sender": [clusters[i] for i in cand_i],
    "receiver": [clusters[j] for j in cand_j],
    "ligand": lr_active["source_genesymbol"].values[cand_p],
    "receptor": lr_active["target_genesymbol"].values[cand_p],
    "lig_expr": L_mean[cand_i, cand_p],
    "rec_expr": R_mean[cand_j, cand_p],
    "lig_pct": L_pct[cand_i, cand_p],
    "rec_pct": R_pct[cand_j, cand_p],
    "mean_score": obs_mean_score,
    "prod_score": obs_prod_score,
    "pval": pval,
    "fdr": fdr,
    "is_stimulation": lr_active["is_stimulation"].values[cand_p],
    "is_inhibition": lr_active["is_inhibition"].values[cand_p],
    "curation_effort": lr_active["curation_effort"].values[cand_p],
})

# Fast vector lookup for trait hits per pair
pair_hits = {}
for idx_p, row in lr_active.iterrows():
    gs = set(row["source_genesymbol"].split("_")) | set(row["target_genesymbol"].split("_"))
    pair_hits[idx_p] = {
        s: ",".join(sorted(gs & trait_top1k[s])) for s in ["IgAV", "IgAVN", "IgAN"]
    }
for s in ["IgAV", "IgAVN", "IgAN"]:
    res_df[f"{s}_driver_hits"] = [pair_hits[p][s] for p in cand_p]

sig_df = res_df[res_df["fdr"] < 0.05].sort_values(["fdr", "mean_score"], ascending=[True, False]).reset_index(drop=True)
sig_df.to_csv(os.path.join(OUT, "kpmp_significant_lr_interactions_fdr05.csv"), index=False)

# Sender x Receiver count and total weight matrices
cnt_mat = sig_df.groupby(["sender", "receiver"]).size().unstack(fill_value=0).reindex(index=clusters, columns=clusters, fill_value=0)
wt_mat = sig_df.groupby(["sender", "receiver"])["prod_score"].sum().unstack(fill_value=0.0).reindex(index=clusters, columns=clusters, fill_value=0.0)
cnt_mat.to_csv(os.path.join(OUT, "lr_sender_receiver_counts.csv"))
wt_mat.to_csv(os.path.join(OUT, "lr_sender_receiver_weights.csv"))

# Also save IgAVN-driver-linked significant interactions
igavn_links = sig_df[sig_df["IgAVN_driver_hits"] != ""].copy()
igavn_links.to_csv(os.path.join(OUT, "igavn_driver_linked_lr_interactions.csv"), index=False)

print(f"\nTotal significant LR interactions (FDR<0.05): {len(sig_df):,} | IgAVN-driver-linked: {len(igavn_links):,}")
print("\nTop 10 Sender -> Receiver pairs by total communication weight:")
pair_tot = sig_df.groupby(["sender", "receiver"]).agg(n_lr=("ligand", "size"), sum_prod=("prod_score", "sum"), n_igavn=("IgAVN_driver_hits", lambda x: (x != "").sum())).sort_values("sum_prod", ascending=False)
print(pair_tot.head(15).to_string())

print("\nTop 25 IgAVN-driver-linked vascular/glomerular/immune LR signals:")
vasc_glom = {"VSMC-P", "dVSMC", "MC", "MyoF", "EC-GC", "POD", "PEC", "MON", "ncMON", "cDC", "FIB"}
sub_igavn = igavn_links[igavn_links["sender"].isin(vasc_glom) & igavn_links["receiver"].isin(vasc_glom)].head(25)
print(sub_igavn[["sender", "receiver", "ligand", "receptor", "mean_score", "prod_score", "fdr", "IgAVN_driver_hits"]].to_string(index=False))

# 6. Stratify key IgAVN interactions across Normal vs AKI vs CKD donors
dis_rows = []
sig_mask = (fdr < 0.05) & (res_df["IgAVN_driver_hits"].values != "")
si, sj, sp_idx = cand_i[sig_mask], cand_j[sig_mask], cand_p[sig_mask]
for dis_name in ["normal", "acute kidney injury", "chronic kidney disease"]:
    dis_mask = (adata.obs["disease"] == dis_name).values
    sub_a = adata[dis_mask]
    Xd = X_lr[dis_mask, :]
    dcodes = pd.Categorical(sub_a.obs["celltype_clean"], categories=clusters).codes
    Zd = sp.csr_matrix((np.ones(len(dcodes)), (np.arange(len(dcodes)), dcodes)), shape=(len(dcodes), K))
    dsizes = np.maximum(1.0, np.asarray(Zd.sum(axis=0)).ravel())
    dm = (Zd.T @ Xd) / dsizes[:, None]
    dp = (Zd.T @ (Xd > 0).astype(np.float64)) / dsizes[:, None]
    Lm_d, Rm_d, _, _ = calc_complex_matrices(dm, dp)
    Lm_d, Rm_d = Lm_d[:, active_mask], Rm_d[:, active_mask]
    s_prod = Lm_d[si, sp_idx] * Rm_d[sj, sp_idx]
    for k_idx in range(len(si)):
        dis_rows.append({
            "disease": dis_name,
            "sender": clusters[si[k_idx]],
            "receiver": clusters[sj[k_idx]],
            "pair": f"{lr_active['source_genesymbol'].iloc[sp_idx[k_idx]]} -> {lr_active['target_genesymbol'].iloc[sp_idx[k_idx]]}",
            "prod_score": s_prod[k_idx],
            "driver": pair_hits[sp_idx[k_idx]]["IgAVN"],
        })
dis_lr_df = pd.DataFrame(dis_rows)
dis_lr_df.to_csv(os.path.join(OUT, "igavn_driver_lr_by_disease.csv"), index=False)

# Print disease delta (CKD/AKI vs normal) and curated IgAVN growth-factor/vascular signaling pairs
dis_piv = dis_lr_df.pivot_table(index=["sender", "receiver", "pair", "driver"], columns="disease", values="prod_score").reset_index()
dis_piv["aki_vs_norm"] = dis_piv["acute kidney injury"] - dis_piv["normal"]
dis_piv["ckd_vs_norm"] = dis_piv["chronic kidney disease"] - dis_piv["normal"]
dis_piv.to_csv(os.path.join(OUT, "igavn_driver_lr_disease_delta.csv"), index=False)

print("\nTop CKD-elevated IgAVN-driver LR links (CKD - Normal > 0) within vascular/glomerular/immune niches:")
vasc_glom_all = {"VSMC-P", "dVSMC", "REN", "MC", "MyoF", "FIB", "EC-GC", "cycEC", "POD", "PEC", "MON", "ncMON", "cDC", "MAC-M2"}
sub_d = dis_piv[dis_piv["sender"].isin(vasc_glom_all) & dis_piv["receiver"].isin(vasc_glom_all)].sort_values("ckd_vs_norm", ascending=False)
print(sub_d.head(15)[["sender", "receiver", "pair", "driver", "normal", "acute kidney injury", "chronic kidney disease", "ckd_vs_norm"]].to_string(index=False))

print("\nTop non-ECM signaling IgAVN-driver LR links (PDGF/TGFB/VEGF/FGF/NOTCH/EPH/CXCL/CCL/EDN/ANGPT):")
sig_kw = "PDGF|TGF|VEGF|FGF|NOTCH|JAG|DLL|EPH|EFN|CXCL|CCL|EDN|ANGPT|IGF|CD40|TNF|IL6|LIF"
sub_sig = igavn_links[
    (igavn_links["ligand"].str.contains(sig_kw) | igavn_links["receptor"].str.contains(sig_kw))
    & igavn_links["sender"].isin(vasc_glom_all)
    & igavn_links["receiver"].isin(vasc_glom_all)
].drop_duplicates(subset=["sender", "receiver", "ligand", "receptor"]).head(25)
print(sub_sig[["sender", "receiver", "ligand", "receptor", "prod_score", "fdr", "IgAVN_driver_hits"]].to_string(index=False))
print(f"\n=== Cell-Cell Communication complete in {time.time() - t0:.1f}s ===")
