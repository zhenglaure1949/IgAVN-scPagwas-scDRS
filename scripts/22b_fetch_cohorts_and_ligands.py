import json
import os
import re
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
COHORT_DIR = os.path.join(BASE, "data", "raw", "cohorts")
PDB_DIR = os.path.join(BASE, "data", "raw", "pdb")
LIG_DIR = os.path.join(PDB_DIR, "ccd_ligands")
os.makedirs(COHORT_DIR, exist_ok=True)
os.makedirs(LIG_DIR, exist_ok=True)

def make_session():
    s = requests.Session()
    retry = Retry(total=5, backoff_factor=0.8, status_forcelist=[429, 500, 502, 503, 504], allowed_methods=["GET", "POST"])
    adapter = HTTPAdapter(max_retries=retry, pool_connections=20, pool_maxsize=20)
    s.mount("https://", adapter)
    s.mount("http://", adapter)
    s.headers.update({"User-Agent": "Mozilla/5.0 IgAVN-Research/1.0"})
    return s

S = make_session()

print("=== 1. Download Exact RCSB CCD Ligand SDFs ===", flush=True)
for cid in ["KSA", "STU", "KQV", "J2V", "VFS", "YDW"]:
    url = f"https://files.rcsb.org/ligands/download/{cid}_ideal.sdf"
    r = S.get(url, timeout=30)
    out = os.path.join(LIG_DIR, f"{cid}_ideal.sdf")
    with open(out, "wb") as f:
        f.write(r.content)
    print(f"  {cid}: status={r.status_code} bytes={len(r.content)}", flush=True)

# Also check RCSB alternative STAT3 structures (6NJS, 6TLC) vs 6NUQ
for pdb_id in ["6NJS", "6TLC"]:
    r = S.get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", timeout=30)
    if r.status_code == 200:
        d = r.json()
        title = d.get("struct", {}).get("title")
        res = d.get("rcsb_entry_info", {}).get("resolution_combined")
        print(f"  Alt PDB {pdb_id}: res={res} | {title}", flush=True)

print("\n=== 2. Check EBI BioStudies Info + Files for Glomerular & PBMC Cohorts ===", flush=True)
ebi_studies = ["E-MTAB-13676", "E-MTAB-12008", "E-MTAB-1944", "E-GEOD-104948", "E-GEOD-93798", "E-GEOD-37460", "E-GEOD-58539", "E-GEOD-14795", "E-GEOD-41744", "E-GEOD-108109"]
summary = {}
for acc in ebi_studies:
    try:
        info = S.get(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}/info", timeout=25).json()
        http_base = info.get("ftpLink", "").replace("ftp://", "https://")
        sdrf_url = f"{http_base}/Files/{acc}.sdrf.txt"
        rs = S.get(sdrf_url, timeout=40)
        sdrf_path = os.path.join(COHORT_DIR, f"{acc}.sdrf.txt")
        if rs.status_code == 200 and len(rs.content) > 50:
            with open(sdrf_path, "wb") as f:
                f.write(rs.content)
        idf_url = f"{http_base}/Files/{acc}.idf.txt"
        ri = S.get(idf_url, timeout=25)
        title = ""
        if ri.status_code == 200:
            with open(os.path.join(COHORT_DIR, f"{acc}.idf.txt"), "wb") as f:
                f.write(ri.content)
            for l in ri.text.splitlines():
                if l.startswith("Investigation Title") and "\t" in l:
                    title = l.split("\t", 1)[1].strip()
        # Check study JSON via /studies/{acc} to get non-CEL processed files without parsing giant directory HTML!
        sj = S.get(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}", timeout=30).json()
        # Collect files recursively from sections
        proc_files = []
        def walk(node):
            if isinstance(node, dict):
                if "files" in node and isinstance(node["files"], list):
                    for fl in node["files"]:
                        if isinstance(fl, dict) and fl.get("path"):
                            p = fl["path"]
                            if not p.lower().endswith((".cel", ".cel.gz")):
                                proc_files.append(p)
                for k, v in node.items():
                    if k != "files":
                        walk(v)
            elif isinstance(node, list):
                for x in node:
                    walk(x)
        walk(sj)
        proc_files = list(dict.fromkeys(proc_files))
        summary[acc] = {"http_base": http_base, "title": title, "sdrf_ok": rs.status_code == 200, "sdrf_lines": len(rs.text.splitlines()) - 1 if rs.status_code == 200 else 0, "non_cel_files": proc_files[:20], "non_cel_total": len(proc_files)}
        print(f"  [{acc}] rows={summary[acc]['sdrf_lines']} non_cel={len(proc_files)} sample={proc_files[:5]} | {title[:70]}", flush=True)
    except Exception as e:
        print(f"  [{acc}] ERR: {e}", flush=True)
        summary[acc] = {"error": str(e)}

print("\n=== 3. Probe Refine.bio Dataset API Capabilities ===", flush=True)
try:
    r_opt = S.options("https://api.refine.bio/v1/datasets/", timeout=20)
    print("refine.bio OPTIONS /v1/datasets/:", r_opt.status_code, r_opt.text[:500], flush=True)
except Exception as e:
    print("refine.bio OPTIONS err:", e, flush=True)

with open(os.path.join(COHORT_DIR, "ebi_fast_catalog.json"), "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)
