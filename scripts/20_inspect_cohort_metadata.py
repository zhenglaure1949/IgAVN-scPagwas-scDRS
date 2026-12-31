import json
import os
import urllib.parse
import urllib.request

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
COHORT_DIR = os.path.join(BASE, "data", "raw", "cohorts")

def fetch_text(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Python-urllib/IgAVN-Research"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return r.read().decode("utf-8", errors="replace")

def fetch_json(url):
    return json.loads(fetch_text(url))

with open(os.path.join(COHORT_DIR, "cohort_probe.json"), encoding="utf-8") as f:
    probe = json.load(f)

print("=== 1. Refine.bio Experiment Details ===")
candidates = ["GSE104948", "GSE93798", "GSE14795", "GSE35488", "GSE35489", "GSE58539", "GSE108109", "GSE108112", "GSE108113", "SRP197945"]
details = {}
for acc in candidates:
    try:
        d = fetch_json(f"https://api.refine.bio/v1/experiments/{acc}/")
        samples = fetch_json(f"https://api.refine.bio/v1/samples/?experiment_accession_code={acc}&limit=300").get("results", [])
        details[acc] = {
            "title": d.get("title"),
            "desc": str(d.get("description"))[:300],
            "num_processed": d.get("num_processed_samples"),
            "num_total": d.get("num_total_samples"),
            "platforms": d.get("platform_names"),
            "sample_titles": [s.get("title") for s in samples[:15]],
        }
        print(f"\n[{acc}] {d.get('num_processed_samples')}/{d.get('num_total_samples')} | {d.get('title')}")
        print("  Platforms:", d.get("platform_names"))
        print("  Sample titles (first 10):", [s.get("title") for s in samples[:10]])
    except Exception as e:
        print(f"[{acc}] ERROR:", e)

print("\n=== 2. EBI BioStudies ArrayExpress Files Check (HTTP mirror of ftpLink) ===")
for acc in ["E-GEOD-104948", "E-GEOD-93798", "E-GEOD-37460", "E-GEOD-58572", "E-MTAB-13676", "E-MTAB-13739"]:
    try:
        info = fetch_json(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}/info")
        ftp_url = info.get("ftpLink", "")
        http_base = ftp_url.replace("ftp://", "https://") if ftp_url else ""
        # Check study JSON for links/files and SDRF
        sdrf_url = f"{http_base}/Files/{acc}.sdrf.txt" if http_base else ""
        study_json = fetch_json(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}")
        print(f"\n[EBI {acc}] http_base: {http_base}")
        if sdrf_url:
            try:
                sdrf_head = fetch_text(sdrf_url).splitlines()[:5]
                print(f"  SDRF OK ({len(sdrf_head)} sample lines shown):", sdrf_head[0][:140])
            except Exception as e_s:
                print(f"  SDRF check failed ({sdrf_url}):", e_s)
        # Check if processed/file-list exists via file search API
        flist = fetch_json(f"https://www.ebi.ac.uk/biostudies/api/v1/files/{acc}/?pageSize=20")
        hits = [(x.get("path"), x.get("size")) for x in flist.get("hits", [])]
        print(f"  Files API hits ({flist.get('totalHits')}):", [h for h in hits if not str(h[0]).endswith(".CEL")][:8])
    except Exception as e:
        print(f"[EBI {acc}] ERROR:", e)

with open(os.path.join(COHORT_DIR, "cohort_details.json"), "w", encoding="utf-8") as f:
    json.dump(details, f, indent=2, ensure_ascii=False)
