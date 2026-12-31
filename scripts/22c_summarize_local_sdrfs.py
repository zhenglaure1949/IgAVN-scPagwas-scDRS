import os
import json
import pandas as pd

COHORT_DIR = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS\data\raw\cohorts"
with open(os.path.join(COHORT_DIR, "ebi_fast_catalog.json"), encoding="utf-8") as f:
    cat = json.load(f)

out = {}
for acc, meta in cat.items():
    sdrf_path = os.path.join(COHORT_DIR, f"{acc}.sdrf.txt")
    if not os.path.exists(sdrf_path):
        continue
    df = pd.read_csv(sdrf_path, sep="\t", dtype=str).fillna("")
    # Deduplicate rows by Source Name or Assay Name if paired-end RNA-seq duplicates rows
    n_rows = len(df)
    uniq_sources = df["Source Name"].nunique() if "Source Name" in df.columns else n_rows
    cols_summary = {}
    for c in df.columns:
        cl = c.lower()
        if any(k in cl for k in ["disease", "organism part", "cell type", "subtype", "egfr", "gfr", "creatinine", "title", "source_name", "array design", "derived array data file", "array data file", "factor value", "remission", "clinical"]):
            vc = df[c].value_counts()
            cols_summary[c] = {"n_unique": len(vc), "top": vc.head(10).to_dict()}
    derived_col = next((c for c in df.columns if c.strip().lower() == "derived array data file"), None)
    derived_vals = [x for x in df[derived_col].unique().tolist() if x] if derived_col else []
    array_col = next((c for c in df.columns if c.strip().lower() == "array data file"), None)
    array_vals = [x for x in df[array_col].unique().tolist() if x] if array_col else []
    adf_col = next((c for c in df.columns if "array design ref" in c.lower()), None)
    adfs = df[adf_col].value_counts().to_dict() if adf_col else {}

    out[acc] = {
        "title": meta.get("title"),
        "http_base": meta.get("http_base"),
        "n_rows": n_rows,
        "uniq_sources": uniq_sources,
        "adfs": adfs,
        "n_derived_files": len(derived_vals),
        "derived_sample": derived_vals[:5],
        "n_array_files": len(array_vals),
        "array_sample": array_vals[:5],
        "cols_summary": cols_summary,
    }
    print(f"\n=== {acc} (rows={n_rows}, uniq_src={uniq_sources}) | {meta.get('title')} ===", flush=True)
    print(f"  ADFs={adfs} | derived({len(derived_vals)})={derived_vals[:3]} | array({len(array_vals)})={array_vals[:3]}", flush=True)
    for k, v in cols_summary.items():
        if "derived" not in k.lower() and "array data" not in k.lower():
            print(f"  [{k}] (n={v['n_unique']}): {list(v['top'].items())[:8]}", flush=True)

with open(os.path.join(COHORT_DIR, "sdrf_summary.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, indent=2, ensure_ascii=False)
