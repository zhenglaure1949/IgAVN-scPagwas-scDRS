from pathlib import Path
import anndata as ad
import pandas as pd

RAW = Path(r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS\data\raw")
adata = ad.read_h5ad(RAW / "kpmp_scRNA_adult_kidney_v1.h5ad", backed="r")
obs = adata.obs.copy()
print("Total cells:", len(obs))
print("\n=== All subclass.l1 counts ===")
print(obs["subclass.l1"].value_counts())
print("\n=== All subclass.l2 counts ===")
print(obs["subclass.l2"].value_counts().to_string())
print("\n=== All cell_type counts ===")
print(obs["cell_type"].value_counts().to_string())
print("\n=== disease x subclass.l1 ===")
print(pd.crosstab(obs["subclass.l1"], obs["disease"]))
print("\n=== sample feature_name uniqueness ===")
var = adata.var.copy()
print("Total var:", len(var), "Non-null feature_name:", var["feature_name"].notna().sum(), "Unique feature_name:", var["feature_name"].nunique())
print("Example feature_names:", var["feature_name"].head(10).tolist())
