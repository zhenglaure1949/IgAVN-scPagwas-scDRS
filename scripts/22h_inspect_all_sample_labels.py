import gzip
import os
import pandas as pd

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
MAT_DIR = os.path.join(BASE, "data", "raw", "cohorts", "matrices")

for fn in sorted(os.listdir(MAT_DIR)):
    if not fn.endswith("_series_matrix.txt.gz"):
        continue
    p = os.path.join(MAT_DIR, fn)
    meta = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as gz:
        for line in gz:
            line = line.rstrip("\r\n")
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                parts = line.split("\t")
                k = parts[0]
                vals = [x.strip('"') for x in parts[1:]]
                idx = 0
                nk = k
                while nk in meta:
                    idx += 1
                    nk = f"{k}#{idx}"
                meta[nk] = vals
    df_m = pd.DataFrame(meta)
    print(f"\n=== {fn} (N={len(df_m)}) ===")
    for col in df_m.columns:
        if any(x in col for x in ["source_name", "characteristics", "title"]):
            vc = df_m[col].value_counts()
            if len(vc) <= 25:
                print(f"  {col}: {vc.to_dict()}")
            else:
                print(f"  {col} (n={len(vc)} uniq): {list(vc.index[:6])}")
