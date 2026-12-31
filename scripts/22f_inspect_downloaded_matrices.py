import gzip
import os
import pandas as pd

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
MAT_DIR = os.path.join(BASE, "data", "raw", "cohorts", "matrices")
EMTAB_PATH = os.path.join(BASE, "data", "raw", "cohorts", "files", "E-MTAB-13676", "allCounts.clean.tab")

print("=== 1. E-MTAB-13676 Counts Preview ===")
with open(EMTAB_PATH, "r", encoding="utf-8", errors="replace") as f:
    for i in range(5):
        print(" ", f.readline()[:160].strip())

print("\n=== 2. GEO Series Matrix Previews ===")
for fn in sorted(os.listdir(MAT_DIR)):
    if not fn.endswith("_series_matrix.txt.gz"):
        continue
    p = os.path.join(MAT_DIR, fn)
    meta = {}
    table_lines = []
    in_table = False
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as gz:
        for line in gz:
            line = line.rstrip("\r\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                if len(table_lines) < 5:
                    table_lines.append(line)
            elif line.startswith("!Sample_"):
                parts = line.split("\t")
                k = parts[0]
                vals = [x.strip('"') for x in parts[1:]]
                if k not in meta:
                    meta[k] = vals
                else:
                    # Handle multiple !Sample_characteristics_ch1 rows
                    idx = 1
                    nk = f"{k}#{idx}"
                    while nk in meta:
                        idx += 1
                        nk = f"{k}#{idx}"
                    meta[nk] = vals
    n_samples = len(meta.get("!Sample_geo_accession", []))
    titles = meta.get("!Sample_title", [])[:5]
    chars = {k: v[:4] for k, v in meta.items() if "characteristics" in k or "source_name" in k}
    hdr = table_lines[0].split("\t")[:6] if table_lines else []
    row1 = table_lines[1].split("\t")[:6] if len(table_lines) > 1 else []
    print(f"\n[{fn}] n_samples={n_samples}")
    print(f"  titles={titles}")
    for ck, cv in list(chars.items())[:5]:
        print(f"  {ck}: {cv}")
    print(f"  table_hdr={hdr}")
    print(f"  table_row1={row1}")
