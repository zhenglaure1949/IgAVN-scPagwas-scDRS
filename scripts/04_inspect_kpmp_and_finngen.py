import gzip
from pathlib import Path
import anndata as ad
import pandas as pd

BASE = Path(r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS")
RAW = BASE / "data" / "raw"

print("=== 1. Inspecting KPMP h5ad (backed='r') ===")
adata = ad.read_h5ad(RAW / "kpmp_scRNA_adult_kidney_v1.h5ad", backed="r")
print("Shape:", adata.shape)
print("Has .raw:", adata.raw is not None)
if adata.raw is not None:
    print("Raw shape:", adata.raw.shape)
print("obs columns:", list(adata.obs.columns))
for col in ["cell_type", "disease", "tissue", "assay", "sex", "development_stage", "subclass.l1", "subclass.l2", "Condition"]:
    if col in adata.obs.columns:
        print(f"\n--- obs['{col}'] value_counts (top 25) ---")
        print(adata.obs[col].value_counts().head(25))

print("\nvar columns:", list(adata.var.columns))
print(adata.var.head(5))
if adata.raw is not None:
    print("raw.var columns:", list(adata.raw.var.columns))
    print(adata.raw.var.head(5))

# Check sample values in X and raw.X
X_sub = adata.X[:5, :20]
if hasattr(X_sub, "toarray"):
    X_sub = X_sub.toarray()
print("\nSample X values (max, min, dtype):", X_sub.max(), X_sub.min(), X_sub.dtype)
if adata.raw is not None:
    rX_sub = adata.raw.X[:5, :20]
    if hasattr(rX_sub, "toarray"):
        rX_sub = rX_sub.toarray()
    print("Sample raw.X values (max, min, dtype):", rX_sub.max(), rX_sub.min(), rX_sub.dtype)

print("\n=== 2. Inspecting FinnGen R12 Headers ===")
for fn in [
    "finngen_R12_N14_HENOCHSCHONLEIN_NEPHRITIS.gz",
    "finngen_R12_D3_ALLERGPURPURA.gz",
    "finngen_R12_N14_IGA_NEPHROPATHY.gz",
]:
    p = RAW / fn
    with gzip.open(p, "rt", encoding="utf-8") as f:
        header = f.readline().strip()
        sample_rows = [f.readline().strip() for _ in range(3)]
    print(f"\nFile: {fn} ({p.stat().st_size / (1024**2):.1f} MB)")
    print("  Header:", header)
    for r in sample_rows:
        print("  Row:", r[:160])
