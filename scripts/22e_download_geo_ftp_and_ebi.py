import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
import urllib.request
import ssl

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
MAT_DIR = os.path.join(BASE, "data", "raw", "cohorts", "matrices")
GPL_DIR = os.path.join(BASE, "data", "raw", "cohorts", "gpl")
os.makedirs(MAT_DIR, exist_ok=True)
os.makedirs(GPL_DIR, exist_ok=True)

# Strict exclusion guard: NEVER access GSE127136
SERIES_IDS = ["GSE104948", "GSE93798", "GSE108109", "GSE41744", "GSE58539", "GSE14795", "GSE37460", "GSE35488"]
assert "GSE127136" not in SERIES_IDS

CTX = ssl.create_default_context()


def series_prefix(gse):
    num = gse.replace("GSE", "")
    if len(num) <= 3:
        return "GSEnnn"
    return "GSE" + num[:-3] + "nnn"


def curl_get_text(url, timeout=25):
    r = subprocess.run(["curl.exe", "-sSL", "--max-time", str(timeout), url], capture_output=True, text=True, errors="replace")
    if r.returncode != 0:
        raise RuntimeError(f"curl failed {r.returncode}: {url} | {r.stderr[:200]}")
    return r.stdout


def curl_download(url, dst, timeout=180, resume=True):
    if os.path.exists(dst) and os.path.getsize(dst) > 5000 and not resume:
        return (dst, "cached", os.path.getsize(dst))
    cmd = ["curl.exe", "-sSL", "--retry", "3", "--max-time", str(timeout)]
    if resume and os.path.exists(dst):
        cmd.extend(["-C", "-"])
    cmd.extend(["-o", dst, url])
    r = subprocess.run(cmd, capture_output=True, text=True, errors="replace")
    if r.returncode != 0:
        raise RuntimeError(f"curl dl failed rc={r.returncode} url={url} err={r.stderr[:200]}")
    return (dst, "ok", os.path.getsize(dst))


print("=== 1. Resume E-MTAB-13676 allCounts.clean.tab from EBI ===", flush=True)
emtab_dst = os.path.join(BASE, "data", "raw", "cohorts", "files", "E-MTAB-13676", "allCounts.clean.tab")
os.makedirs(os.path.dirname(emtab_dst), exist_ok=True)
try:
    res = curl_download("https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/676/E-MTAB-13676/Files/allCounts.clean.tab", emtab_dst, timeout=300, resume=True)
    print(f"  E-MTAB-13676 allCounts.clean.tab: {res[1]} bytes={res[2]}", flush=True)
except Exception as e:
    print(f"  E-MTAB-13676 WARN (continuing with other cohorts): {e}", flush=True)

print("\n=== 2. Discover & Download series_matrix.txt.gz from NCBI GEO FTP ===", flush=True)
dl_jobs = []
for gse in SERIES_IDS:
    pref = series_prefix(gse)
    idx_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pref}/{gse}/matrix/"
    try:
        html = curl_get_text(idx_url, timeout=20)
        files = sorted(set(re.findall(r'href="([^"]*series_matrix\.txt\.gz)"', html)))
        print(f"  [{gse}] matrix files: {files}", flush=True)
        for fn in files:
            dl_jobs.append((gse, idx_url + fn, os.path.join(MAT_DIR, fn)))
    except Exception as e:
        print(f"  [{gse}] matrix index ERR: {e}", flush=True)

with ThreadPoolExecutor(max_workers=6) as ex:
    futs = {ex.submit(curl_download, u, d, 120, False): (g, d) for g, u, d in dl_jobs}
    for fut in as_completed(futs):
        g, d = futs[fut]
        try:
            res = fut.result()
            print(f"  Downloaded [{g}] {os.path.basename(d)}: bytes={res[2]}", flush=True)
        except Exception as e:
            print(f"  ERR [{g}] {os.path.basename(d)}: {e}", flush=True)

print("\n=== 3. Extract Required Platform (GPL) IDs & Fetch Annotation Tables ===", flush=True)
import gzip
gpls = set()
for fn in os.listdir(MAT_DIR):
    if fn.endswith("_series_matrix.txt.gz"):
        with gzip.open(os.path.join(MAT_DIR, fn), "rt", encoding="utf-8", errors="replace") as gz:
            for line in gz:
                if line.startswith("!Series_platform_id"):
                    for g in re.findall(r"GPL\d+", line):
                        gpls.add(g)
                if line.startswith("!series_matrix_table_begin"):
                    break
print("  Required GPL platforms:", sorted(gpls), flush=True)

def gpl_prefix(gpl):
    num = gpl.replace("GPL", "")
    if len(num) <= 3:
        return "GPLnnn"
    return "GPL" + num[:-3] + "nnn"

for gpl in sorted(gpls):
    pref = gpl_prefix(gpl)
    annot_url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{pref}/{gpl}/annot/{gpl}.annot.gz"
    soft_url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{pref}/{gpl}/soft/{gpl}_family.soft.gz"
    dst_a = os.path.join(GPL_DIR, f"{gpl}.annot.gz")
    dst_s = os.path.join(GPL_DIR, f"{gpl}_family.soft.gz")
    try:
        r = curl_download(annot_url, dst_a, timeout=90, resume=False)
        if r[2] > 2000:
            # Verify it is gzip not HTML 404
            with open(dst_a, "rb") as fh:
                if fh.read(2) == b"\x1f\x8b":
                    print(f"  GPL {gpl}: annot.gz OK bytes={r[2]}", flush=True)
                    continue
        os.remove(dst_a)
    except Exception:
        if os.path.exists(dst_a):
            os.remove(dst_a)
    try:
        r = curl_download(soft_url, dst_s, timeout=120, resume=False)
        print(f"  GPL {gpl}: soft.gz OK bytes={r[2]}", flush=True)
    except Exception as e:
        print(f"  GPL {gpl}: ERR {e}", flush=True)

print("Finished downloading external cohorts and GPL annotations.", flush=True)
