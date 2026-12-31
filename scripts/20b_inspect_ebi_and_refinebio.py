import json
import os
import re
import ssl
import time
import urllib.parse
import urllib.request

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
COHORT_DIR = os.path.join(BASE, "data", "raw", "cohorts")
os.makedirs(COHORT_DIR, exist_ok=True)

CTX = ssl.create_default_context()


def fetch_text(url, timeout=60, retries=3):
    last_err = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 IgAVN-Research"})
            with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
                return r.read().decode("utf-8", errors="replace")
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (i + 1))
    raise last_err


def fetch_json(url, timeout=60):
    return json.loads(fetch_text(url, timeout=timeout))


def inspect_ebi_sdrf(acc):
    info = fetch_json(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}/info", timeout=45)
    ftp_url = info.get("ftpLink", "")
    http_base = ftp_url.replace("ftp://", "https://")
    sdrf_url = f"{http_base}/Files/{acc}.sdrf.txt"
    txt = fetch_text(sdrf_url, timeout=60)
    lines = [l for l in txt.splitlines() if l.strip()]
    header = lines[0].split("\t")
    rows = [l.split("\t") for l in lines[1:]]
    # Summarize unique non-trivial annotation columns
    col_summary = {}
    for idx, col in enumerate(header):
        cl = col.lower()
        if any(k in cl for k in ["title", "disease", "diagnosis", "organism_part", "tissue", "cell_type", "sample_source", "egfr", "gfr", "creatinine", "proteinuria", "stage", "group", "status", "oxford", "mest", "clinical", "derived array data file", "array data file", "comment[sample_characteristics]"]):
            vals = sorted({r[idx] for r in rows if idx < len(r) and r[idx].strip()})
            col_summary[col] = {"n_unique": len(vals), "examples": vals[:12]}
    # Check HTML listing of /Files/ to see processed matrices
    files_html = fetch_text(f"{http_base}/Files/", timeout=60)
    all_files = re.findall(r'href="([^"?/][^"]*)"', files_html)
    non_cel = [f for f in all_files if not f.endswith((".CEL", ".CEL.gz", ".cel", ".cel.gz")) and not f.startswith("http")]
    return {
        "accession": acc,
        "http_base": http_base,
        "n_rows": len(rows),
        "n_cols": len(header),
        "headers": header,
        "col_summary": col_summary,
        "non_cel_files": non_cel[:30],
    }


print("=== 1. EBI ArrayExpress SDRF & Files Inspection ===", flush=True)
ebi_accs = ["E-GEOD-104948", "E-GEOD-93798", "E-GEOD-37460", "E-GEOD-14795", "E-GEOD-58539", "E-GEOD-73953", "E-MTAB-13676", "E-MTAB-13739"]
ebi_out = {}
for acc in ebi_accs:
    try:
        res = inspect_ebi_sdrf(acc)
        ebi_out[acc] = res
        print(f"\n[{acc}] rows={res['n_rows']}, non_cel={res['non_cel_files'][:8]}", flush=True)
        for k, v in res["col_summary"].items():
            print(f"  {k} (n={v['n_unique']}): {v['examples'][:6]}", flush=True)
    except Exception as e:
        print(f"[{acc}] ERROR: {e}", flush=True)
        ebi_out[acc] = {"error": str(e)}

print("\n=== 2. Refine.bio Experiment & Search Inspection ===", flush=True)
ref_searches = [
    ("IgA_vasculitis_Henoch", "https://api.refine.bio/v1/experiments/?search=Henoch&limit=20"),
    ("IgA_nephropathy_PBMC", "https://api.refine.bio/v1/experiments/?search=IgA%20nephropathy%20peripheral%20blood&limit=20"),
    ("IgA_nephropathy", "https://api.refine.bio/v1/experiments/?search=IgA%20nephropathy&limit=20"),
    ("ANCA_vasculitis_blood", "https://api.refine.bio/v1/experiments/?search=vasculitis%20PBMC&limit=20"),
]
ref_search_out = {}
for tag, url in ref_searches:
    try:
        d = fetch_json(url, timeout=60)
        hits = []
        for x in d.get("results", []):
            hits.append({
                "accession_code": x.get("accession_code"),
                "title": x.get("title"),
                "num_processed": x.get("num_processed_samples"),
                "num_total": x.get("num_total_samples"),
                "organisms": x.get("organisms"),
                "technology": x.get("technology"),
            })
        ref_search_out[tag] = hits
        print(f"\n[Search {tag}] {len(hits)} hits:", flush=True)
        for h in hits[:10]:
            print(f"  {h['accession_code']} ({h['num_processed']}/{h['num_total']}, {h['technology']}): {str(h['title'])[:110]}", flush=True)
    except Exception as e:
        print(f"[Search {tag}] ERROR: {e}", flush=True)

# Check specific refine.bio experiments that timed out or had PBMC interest
ref_accs = ["GSE104948", "SRP197945", "GSE73953", "GSE14795", "GSE58539", "GSE35489", "GSE37460", "GSE108109"]
ref_details = {}
for acc in ref_accs:
    try:
        d = fetch_json(f"https://api.refine.bio/v1/experiments/{acc}/", timeout=90)
        s = fetch_json(f"https://api.refine.bio/v1/samples/?experiment_accession_code={acc}&limit=100", timeout=90).get("results", [])
        ref_details[acc] = {
            "title": d.get("title"),
            "desc": str(d.get("description"))[:400],
            "num_processed": d.get("num_processed_samples"),
            "num_total": d.get("num_total_samples"),
            "technology": d.get("technology"),
            "source_first_10": [x.get("source_name") for x in s[:10]],
            "titles_first_10": [x.get("title") for x in s[:10]],
            "organism_part": sorted({str(x.get("organism_part")) for x in s}),
        }
        print(f"\n[Ref {acc}] {d.get('num_processed_samples')}/{d.get('num_total_samples')} | {d.get('technology')} | parts={ref_details[acc]['organism_part']}", flush=True)
        print("  Title:", d.get("title"), flush=True)
        print("  Samples:", ref_details[acc]["titles_first_10"][:6], flush=True)
    except Exception as e:
        print(f"[Ref {acc}] ERROR: {e}", flush=True)
        ref_details[acc] = {"error": str(e)}

with open(os.path.join(COHORT_DIR, "ebi_and_refinebio_inspection.json"), "w", encoding="utf-8") as f:
    json.dump({"ebi": ebi_out, "refinebio_search": ref_search_out, "refinebio_details": ref_details}, f, indent=2, ensure_ascii=False)
print("\nSaved ebi_and_refinebio_inspection.json", flush=True)
