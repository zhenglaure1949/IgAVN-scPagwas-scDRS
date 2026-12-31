import gzip, os
BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS\data\raw\cohorts\gpl"
for fn in ["Homo_sapiens.gene_info.gz", "GPL10558.annot.gz", "GPL4133.annot.gz", "GPL96.annot.gz"]:
    p = os.path.join(BASE, fn)
    if not os.path.exists(p):
        print(fn, "MISSING")
        continue
    print(f"=== {fn} ({os.path.getsize(p)} bytes) ===")
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as gz:
        cnt = 0
        for line in gz:
            if line.startswith(("!", "^", "#header")) and fn != "Homo_sapiens.gene_info.gz":
                continue
            if line.startswith("!platform_table_begin"):
                for _ in range(4):
                    print(" ", next(gz, "").strip()[:150])
                break
            if fn == "Homo_sapiens.gene_info.gz":
                print(" ", line.strip()[:150])
                cnt += 1
                if cnt >= 3:
                    break
            elif fn.endswith(".annot.gz") and line.startswith("ID\t"):
                print(" ", line.strip()[:150])
                print(" ", next(gz, "").strip()[:150])
                break
