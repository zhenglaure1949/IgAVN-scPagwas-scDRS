import json
import os
import socket
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests
from requests.adapters import HTTPAdapter
from urllib3.util import connection as urllib3_conn
from urllib3.util.retry import Retry
import pandas as pd

# Force IPv4 to avoid slow/broken IPv6 hangs against ftp.ebi.ac.uk on Windows
urllib3_conn.allowed_gai_family = lambda: socket.AF_INET

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
COHORT_DIR = os.path.join(BASE, "data", "raw", "cohorts")
PDB_DIR = os.path.join(BASE, "data", "raw", "pdb")
OUT_MAT_DIR = os.path.join(BASE, "data", "raw", "cohorts", "files")
os.makedirs(OUT_MAT_DIR, exist_ok=True)


def make_session():
    s = requests.Session()
    retry = Retry(total=5, backoff_factor=0.6, status_forcelist=[429, 500, 502, 503, 504], allowed_methods=["GET"])
    adapter = HTTPAdapter(max_retries=retry, pool_connections=24, pool_maxsize=24)
    s.mount("https://", adapter)
    s.headers.update({"User-Agent": "Mozilla/5.0 IgAVN-Research/1.0"})
    return s


S = make_session()

with open(os.path.join(COHORT_DIR, "sdrf_summary.json"), encoding="utf-8") as f:
    sdrf_sum = json.load(f)


def dl_one(url, dst):
    if os.path.exists(dst) and os.path.getsize(dst) > 50:
        return (dst, "cached", os.path.getsize(dst))
    r = S.get(url, timeout=45)
    r.raise_for_status()
    with open(dst, "wb") as f:
        f.write(r.content)
    return (dst, f"ok:{r.status_code}", len(r.content))


# 1. Check 6NJS.pdb (2.7A STAT3 + SD36)
p6njs = os.path.join(PDB_DIR, "6NJS.pdb")
if not os.path.exists(p6njs):
    dl_one("https://files.rcsb.org/download/6NJS.pdb", p6njs)
    print("Downloaded 6NJS.pdb bytes=", os.path.getsize(p6njs), flush=True)

# 2. Download Array Design Files (ADFs) / Probe annotations if available on EBI BioStudies or Check sample_table headers first
cohorts_to_fetch = ["E-MTAB-13676", "E-GEOD-104948", "E-GEOD-93798", "E-GEOD-108109", "E-GEOD-58539", "E-GEOD-41744", "E-GEOD-37460"]

# Test first derived file of each cohort to verify format & columns
print("\n=== Preview Derived Files ===", flush=True)
for acc in cohorts_to_fetch:
    base_url = sdrf_sum[acc]["http_base"]
    sdrf = pd.read_csv(os.path.join(COHORT_DIR, f"{acc}.sdrf.txt"), sep="\t", dtype=str).fillna("")
    dcol = next((c for c in sdrf.columns if c.strip().lower() == "derived array data file"), None)
    files = sorted({x for x in sdrf[dcol].tolist() if x}) if dcol else []
    acc_dir = os.path.join(OUT_MAT_DIR, acc)
    os.makedirs(acc_dir, exist_ok=True)
    if not files:
        continue
    first = files[0]
    url = f"{base_url}/Files/{first}"
    dst = os.path.join(acc_dir, first)
    try:
        res = dl_one(url, dst)
        with open(dst, "r", encoding="utf-8", errors="replace") as fh:
            preview = [next(fh, "").strip() for _ in range(4)]
        print(f"[{acc}] n_files={len(files)} first={first} ({res[1]}): {preview[:2]}", flush=True)
    except Exception as e:
        print(f"[{acc}] preview ERR ({url}): {e}", flush=True)

# 3. Download all derived files for the selected cohorts in parallel
print("\n=== Concurrent Download of All Derived Matrices/Tables ===", flush=True)
jobs = []
for acc in cohorts_to_fetch:
    base_url = sdrf_sum[acc]["http_base"]
    sdrf = pd.read_csv(os.path.join(COHORT_DIR, f"{acc}.sdrf.txt"), sep="\t", dtype=str).fillna("")
    dcol = next((c for c in sdrf.columns if c.strip().lower() == "derived array data file"), None)
    files = sorted({x for x in sdrf[dcol].tolist() if x}) if dcol else []
    acc_dir = os.path.join(OUT_MAT_DIR, acc)
    for fn in files:
        jobs.append((acc, f"{base_url}/Files/{fn}", os.path.join(acc_dir, fn)))

ok_cnt = 0
err_list = []
with ThreadPoolExecutor(max_workers=10) as ex:
    fut_map = {ex.submit(dl_one, url, dst): (acc, url, dst) for acc, url, dst in jobs}
    for fut in as_completed(fut_map):
        acc, url, dst = fut_map[fut]
        try:
            fut.result()
            ok_cnt += 1
            if ok_cnt % 50 == 0 or ok_cnt == len(jobs):
                print(f"  Progress: {ok_cnt}/{len(jobs)} files ready", flush=True)
        except Exception as e:
            err_list.append((acc, os.path.basename(dst), str(e)))

print(f"Finished cohort files: ok={ok_cnt}/{len(jobs)}, errors={len(err_list)}", flush=True)
if err_list:
    print("Errors sample:", err_list[:10], flush=True)

# 4. Also check Array Design ADF files on EBI BioStudies (A-AFFY-44, A-GEOD-19983, A-GEOD-10558, A-AGIL-28, A-GEOD-14663, A-GEOD-11670)
adf_dir = os.path.join(COHORT_DIR, "adf")
os.makedirs(adf_dir, exist_ok=True)
print("\n=== Fetch EBI Array Design Files (ADFs) ===", flush=True)
for adf in ["A-AFFY-44", "A-GEOD-19983", "A-GEOD-10558", "A-AGIL-28", "A-GEOD-14663", "A-GEOD-11670"]:
    try:
        info = S.get(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{adf}/info", timeout=25).json()
        hb = info.get("ftpLink", "").replace("ftp://", "https://")
        # Check study JSON or direct {adf}.adf.txt
        sj = S.get(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{adf}", timeout=25).json()
        adf_files = []
        def walk_adf(n):
            if isinstance(n, dict):
                if isinstance(n.get("files"), list):
                    for fl in n["files"]:
                        if isinstance(fl, dict) and fl.get("path"):
                            adf_files.append(fl["path"])
                for k, v in n.items():
                    if k != "files":
                        walk_adf(v)
            elif isinstance(n, list):
                for x in n:
                    walk_adf(x)
        walk_adf(sj)
        target_fn = next((x for x in adf_files if ".adf" in x.lower()), f"{adf}.adf.txt")
        r = dl_one(f"{hb}/Files/{target_fn}", os.path.join(adf_dir, os.path.basename(target_fn)))
        print(f"  ADF {adf}: downloaded {os.path.basename(target_fn)} bytes={r[2]}", flush=True)
    except Exception as e:
        print(f"  ADF {adf}: ERR {e}", flush=True)
