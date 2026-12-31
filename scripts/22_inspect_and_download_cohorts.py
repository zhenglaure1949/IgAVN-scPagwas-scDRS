import json
import os
import re
import ssl
import time
import urllib.request

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
COHORT_DIR = os.path.join(BASE, "data", "raw", "cohorts")
PDB_DIR = os.path.join(BASE, "data", "raw", "pdb")
os.makedirs(COHORT_DIR, exist_ok=True)
CTX = ssl.create_default_context()


def fetch_bytes(url, timeout=45, retries=3):
    last_err = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 IgAVN-Research"})
            with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
                return r.read()
        except Exception as e:
            last_err = e
            time.sleep(1.0 * (i + 1))
    raise last_err


def fetch_text(url, timeout=45):
    return fetch_bytes(url, timeout=timeout).decode("utf-8", errors="replace")


def fetch_json(url, timeout=45):
    return json.loads(fetch_text(url, timeout=timeout))


print("=== A. Fetch Exact RCSB CCD Ligand SMILES & STAT3 Alternative Structures ===", flush=True)
ccd_ids = ["KSA", "STU", "KQV", "J2V", "VFS", "YDW"]
ccd_info = {}
for cid in ccd_ids:
    try:
        d = fetch_json(f"https://data.rcsb.org/rest/v1/core/chemcomp/{cid}")
        desc = d.get("rcsb_chem_comp_descriptor", {})
        comp = d.get("chem_comp", {})
        ccd_info[cid] = {
            "name": comp.get("name"),
            "formula": comp.get("formula"),
            "smiles": desc.get("smiles"),
            "smilesstereo": desc.get("smilesstereo"),
            "inchikey": desc.get("inchikey"),
        }
        print(f"  CCD {cid}: {comp.get('name')} | SMILES={desc.get('smilesstereo') or desc.get('smiles')}", flush=True)
    except Exception as e:
        print(f"  CCD {cid} ERROR: {e}", flush=True)

with open(os.path.join(PDB_DIR, "ccd_ligands.json"), "w", encoding="utf-8") as f:
    json.dump(ccd_info, f, indent=2)

print("\n=== B. Inspect Candidate Open EBI Cohorts (SDRF + File Listings) ===", flush=True)
ebi_targets = [
    "E-GEOD-104948",
    "E-GEOD-93798",
    "E-GEOD-37460",
    "E-GEOD-14795",
    "E-GEOD-58539",
    "E-MTAB-13676",
    "E-MTAB-12008",
    "E-MTAB-1944",
    "E-GEOD-41744",
    "E-GEOD-108109",
]

ebi_catalog = {}
for acc in ebi_targets:
    try:
        info = fetch_json(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}/info", timeout=30)
        http_base = info.get("ftpLink", "").replace("ftp://", "https://")
        if not http_base.startswith("https://"):
            print(f"[{acc}] no http_base: {info.get('ftpLink')}", flush=True)
            continue
        files_html = fetch_text(f"{http_base}/Files/", timeout=30)
        all_files = [f for f in re.findall(r'href="([^"?/][^"]*)"', files_html) if not f.startswith("http")]
        sdrf_name = next((f for f in all_files if f.endswith(".sdrf.txt")), f"{acc}.sdrf.txt")
        sdrf_txt = fetch_text(f"{http_base}/Files/{sdrf_name}", timeout=45)
        sdrf_path = os.path.join(COHORT_DIR, f"{acc}.sdrf.txt")
        with open(sdrf_path, "w", encoding="utf-8") as sf:
            sf.write(sdrf_txt)
        lines = [l for l in sdrf_txt.splitlines() if l.strip()]
        hdr = lines[0].split("\t")
        rows = [l.split("\t") for l in lines[1:]]
        # Summarize key columns
        key_cols = {}
        for i, h in enumerate(hdr):
            hl = h.lower()
            if any(k in hl for k in ["disease", "organism part", "organism_part", "tissue", "cell type", "cell_type", "egfr", "gfr", "creatinine", "derived array data file", "array design ref", "factor value", "comment[sample_source_name]"]):
                vals = {}
                for r in rows:
                    v = r[i].strip() if i < len(r) else ""
                    vals[v] = vals.get(v, 0) + 1
                key_cols[h] = dict(sorted(vals.items(), key=lambda x: -x[1])[:12])
        non_cel = [f for f in all_files if not f.lower().endswith((".cel", ".cel.gz"))]
        # Download IDF as well to know study description & design
        idf_name = next((f for f in all_files if f.endswith(".idf.txt")), None)
        study_title = ""
        if idf_name:
            idf_txt = fetch_text(f"{http_base}/Files/{idf_name}", timeout=30)
            with open(os.path.join(COHORT_DIR, f"{acc}.idf.txt"), "w", encoding="utf-8") as idf:
                idf.write(idf_txt)
            for l in idf_txt.splitlines():
                if l.startswith("Investigation Title"):
                    study_title = l.split("\t", 1)[1].strip() if "\t" in l else ""
        ebi_catalog[acc] = {
            "title": study_title,
            "http_base": http_base,
            "n_rows": len(rows),
            "n_files": len(all_files),
            "non_cel_count": len(non_cel),
            "non_cel_sample": non_cel[:15],
            "key_cols": key_cols,
        }
        print(f"\n[{acc}] rows={len(rows)} non_cel={len(non_cel)} | {study_title[:90]}", flush=True)
        print("  non_cel sample:", non_cel[:8], flush=True)
        for k, v in key_cols.items():
            print(f"  {k}: {list(v.items())[:6]}", flush=True)
    except Exception as e:
        print(f"[{acc}] ERROR: {e}", flush=True)
        ebi_catalog[acc] = {"error": str(e)}

with open(os.path.join(COHORT_DIR, "ebi_cohort_catalog.json"), "w", encoding="utf-8") as f:
    json.dump(ebi_catalog, f, indent=2, ensure_ascii=False)
print("\nSaved ebi_cohort_catalog.json", flush=True)
