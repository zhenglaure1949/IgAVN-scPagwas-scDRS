import json
import os
import urllib.parse
import urllib.request

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
TOOLS = os.path.join(BASE, "tools")
PDB_DIR = os.path.join(BASE, "data", "raw", "pdb")
COHORT_DIR = os.path.join(BASE, "data", "raw", "cohorts")
os.makedirs(TOOLS, exist_ok=True)
os.makedirs(PDB_DIR, exist_ok=True)
os.makedirs(COHORT_DIR, exist_ok=True)

def download(url, out_path):
    req = urllib.request.Request(url, headers={"User-Agent": "Python-urllib/IgAVN-Research"})
    with urllib.request.urlopen(req, timeout=60) as r:
        data = r.read()
    with open(out_path, "wb") as f:
        f.write(data)
    return len(data)

def fetch_json(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Python-urllib/IgAVN-Research", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))

# 1. Download AutoDock Vina v1.2.7 Windows binary
vina_exe = os.path.join(TOOLS, "vina_1.2.7_win.exe")
if not os.path.exists(vina_exe) or os.path.getsize(vina_exe) < 100000:
    sz = download("https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_win.exe", vina_exe)
    print(f"Downloaded vina_1.2.7_win.exe: {sz:,} bytes")
else:
    print(f"Already present vina_1.2.7_win.exe: {os.path.getsize(vina_exe):,} bytes")

# 2. Download 5 co-crystal PDB structures from RCSB
for pdb_id in ["4KIK", "2OIC", "6NUQ", "5QIN", "7JOV", "8X8X"]:
    p_out = os.path.join(PDB_DIR, f"{pdb_id}.pdb")
    if not os.path.exists(p_out) or os.path.getsize(p_out) < 10000:
        sz = download(f"https://files.rcsb.org/download/{pdb_id}.pdb", p_out)
        print(f"Downloaded {pdb_id}.pdb: {sz:,} bytes")

# 3. Probe EBI BioStudies ArrayExpress collection & /info ftpLink + refine.bio + Expression Atlas
probe = {"ebi_info": {}, "ebi_ae_search": {}, "refine_bio": {}, "ebi_gxa": {}}

for acc in ["E-GEOD-104948", "E-GEOD-93798", "E-GEOD-37460", "E-GEOD-32591", "E-GEOD-47183", "E-GEOD-58572", "E-GEOD-73953"]:
    try:
        info = fetch_json(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}/info")
        probe["ebi_info"][acc] = info
        print(f"EBI /info {acc}: ftpLink={info.get('ftpLink')} | files={info.get('files')}")
    except Exception as e:
        probe["ebi_info"][acc] = {"error": str(e)}

for q in ["IgA vasculitis", "Henoch", "vasculitis PBMC", "IgA nephropathy", "glomerular nephritis"]:
    try:
        u = f"https://www.ebi.ac.uk/biostudies/arrayexpress/studies?query={urllib.parse.quote(q)}&pageSize=8"
        # Use API endpoint for arrayexpress collection
        u_api = f"https://www.ebi.ac.uk/biostudies/api/v1/ArrayExpress/search?query={urllib.parse.quote(q)}&pageSize=8"
        d = fetch_json(u_api)
        hits = [{"acc": h.get("accession"), "title": h.get("title")} for h in d.get("hits", [])]
        probe["ebi_ae_search"][q] = hits
        print(f"ArrayExpress '{q}': {d.get('totalHits')} hits -> {[h['acc'] for h in hits[:6]]}")
    except Exception as e:
        print(f"ArrayExpress '{q}' error:", e)

# Check refine.bio API for direct harmonized matrix availability (non-GSE127136 distinct cohorts)
for gse in ["GSE104948", "GSE93798", "GSE37460", "GSE102114", "GSE141295", "GSE175759", "GSE73953", "GSE58572", "GSE115857", "GSE197307"]:
    try:
        d = fetch_json(f"https://api.refine.bio/v1/experiments/{gse}/")
        probe["refine_bio"][gse] = {
            "title": d.get("title"),
            "has_publication": d.get("has_publication"),
            "num_total_samples": d.get("num_total_samples"),
            "num_processed_samples": d.get("num_processed_samples"),
            "platform_names": d.get("platform_names"),
        }
        print(f"refine.bio {gse}: {d.get('num_processed_samples')}/{d.get('num_total_samples')} samples | {str(d.get('title'))[:65]}")
    except Exception as e:
        probe["refine_bio"][gse] = {"error": str(e)}

# Search refine.bio directly for Henoch-Schonlein / IgA vasculitis / IgAN
for q in ["Henoch", "IgA vasculitis", "IgA nephropathy", "vasculitis PBMC"]:
    try:
        d = fetch_json(f"https://api.refine.bio/v1/search/?search={urllib.parse.quote(q)}&limit=10")
        hits = [{"acc": h.get("accession_code"), "n": h.get("num_processed_samples"), "title": h.get("title")} for h in d.get("results", [])]
        probe["refine_bio"][f"search_{q}"] = hits
        print(f"refine.bio search '{q}': {[(h['acc'], h['n']) for h in hits[:6]]}")
    except Exception as e:
        print(f"refine.bio search '{q}' error:", e)

with open(os.path.join(COHORT_DIR, "cohort_probe.json"), "w", encoding="utf-8") as f:
    json.dump(probe, f, indent=2, ensure_ascii=False)
print("Saved cohort_probe.json cleanly!")
