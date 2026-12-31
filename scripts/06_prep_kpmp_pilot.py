from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

BASE = Path(r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS")
RAW = BASE / "data" / "raw"
PROC = BASE / "data" / "processed"
TENX_DIR = PROC / "kpmp_pilot_10x"
TENX_DIR.mkdir(parents=True, exist_ok=True)

CAP_PER_SUBCLASS = 500
SEED = 42

print("Loading KPMP h5ad in backed mode...")
adata_b = ad.read_h5ad(RAW / "kpmp_scRNA_adult_kidney_v1.h5ad", backed="r")
obs = adata_b.obs.copy()

# Stratified sampling across subclass.l2 and disease (keep 100% of rare cell types <= 500)
rng = np.random.default_rng(SEED)
selected_idx = []
for sub, grp in obs.groupby("subclass.l2", observed=True):
    if len(grp) <= CAP_PER_SUBCLASS:
        selected_idx.extend(grp.index.tolist())
    else:
        # Proportional stratified sample by disease within subclass.l2
        parts = []
        for dis, dgrp in grp.groupby("disease", observed=True):
            n_take = max(1, int(round(CAP_PER_SUBCLASS * len(dgrp) / len(grp))))
            n_take = min(n_take, len(dgrp))
            chosen = rng.choice(dgrp.index.to_numpy(), size=n_take, replace=False)
            parts.extend(chosen.tolist())
        # Trim or pad to exact CAP_PER_SUBCLASS
        if len(parts) > CAP_PER_SUBCLASS:
            parts = rng.choice(np.array(parts), size=CAP_PER_SUBCLASS, replace=False).tolist()
        selected_idx.extend(parts)

selected_mask = obs.index.isin(selected_idx)
print(f"Selected {selected_mask.sum():,} / {len(obs):,} cells across {obs['subclass.l2'].nunique()} subclass.l2 groups")

# Load subset into memory cleanly
adata_sub = adata_b[selected_mask].to_memory()

# Extract raw counts from .raw if available
if adata_sub.raw is not None:
    print("Extracting raw UMI counts from .raw.X...")
    raw_var = adata_sub.raw.var.copy()
    X_raw = adata_sub.raw.X.copy()
else:
    raw_var = adata_sub.var.copy()
    X_raw = adata_sub.X.copy()

if not sp.issparse(X_raw):
    X_raw = sp.csr_matrix(X_raw)
else:
    X_raw = X_raw.tocsr()

# Map Ensembl IDs to unique valid HGNC gene symbols
symbols = raw_var["feature_name"].astype(str).tolist()
keep_cols = []
seen_sym = set()
for j, sym in enumerate(symbols):
    if not sym or sym == "nan" or sym.startswith("ENSG"):
        continue
    if sym in seen_sym:
        continue
    seen_sym.add(sym)
    keep_cols.append(j)

X_raw = X_raw[:, keep_cols]
kept_symbols = [symbols[j] for j in keep_cols]
print(f"Kept {len(kept_symbols):,} unique annotated gene symbols")

# Filter genes expressed in at least 10 cells in pilot subset
gene_nnz = np.asarray((X_raw > 0).sum(axis=0)).ravel()
gene_mask = gene_nnz >= 10
X_raw = X_raw[:, gene_mask]
kept_symbols = [s for s, m in zip(kept_symbols, gene_mask) if m]
print(f"After min_cells>=10 filter: {X_raw.shape[0]:,} cells x {X_raw.shape[1]:,} genes")

# Write 10x MarketMatrix (genes x cells) for Seurat::Read10X
import gzip
X_csc = X_raw.T.tocoo()  # genes x cells

with gzip.open(TENX_DIR / "barcodes.tsv.gz", "wt", encoding="utf-8") as f:
    for bc in adata_sub.obs.index:
        f.write(f"{bc}\n")

with gzip.open(TENX_DIR / "features.tsv.gz", "wt", encoding="utf-8") as f:
    for sym in kept_symbols:
        f.write(f"{sym}\t{sym}\tGene Expression\n")

with gzip.open(TENX_DIR / "matrix.mtx.gz", "wb") as f:
    scipy.io.mmwrite(f, X_csc)

meta_cols = [
    "nCount_RNA", "nFeature_RNA", "percent.mt", "subclass.l1", "subclass.l2",
    "cell_type", "disease", "sex", "development_stage", "eGFR", "donor_id"
]
avail_cols = [c for c in meta_cols if c in adata_sub.obs.columns]
adata_sub.obs[avail_cols].to_csv(PROC / "kpmp_pilot_metadata.csv")

# Also save compact AnnData (.h5ad) with symbols for Python visualization / scDRS
adata_clean = ad.AnnData(
    X=X_raw.astype(np.float32),
    obs=adata_sub.obs[avail_cols].copy(),
    var=pd.DataFrame(index=pd.Index(kept_symbols, name="gene_symbol")),
)
adata_clean.write_h5ad(PROC / "kpmp_pilot_raw.h5ad", compression="gzip")

print("Summary of sampled subclass.l1 x disease:")
print(pd.crosstab(adata_sub.obs["subclass.l1"], adata_sub.obs["disease"]))
print(f"Saved 10x matrix -> {TENX_DIR}")
print(f"Saved metadata   -> {PROC / 'kpmp_pilot_metadata.csv'}")
print(f"Saved AnnData    -> {PROC / 'kpmp_pilot_raw.h5ad'}")
