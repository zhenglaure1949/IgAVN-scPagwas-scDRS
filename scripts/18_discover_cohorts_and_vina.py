import json
import os
import urllib.parse
import urllib.request

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
OUT = os.path.join(BASE, "data", "raw", "external_discovery.json")
os.makedirs(os.path.dirname(OUT), exist_ok=True)

def fetch_json(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Python-urllib/IgAVN-Research", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))

results = {"biostudies": {}, "ebi_search": {}, "zenodo": {}, "vina_release": {}, "pdb": {}, "pubchem": {}}

# 1. Check specific EBI BioStudies / ArrayExpress E-GEOD accessions
for acc in ["E-GEOD-104948", "E-GEOD-93798", "E-GEOD-37460", "E-GEOD-102114", "E-GEOD-141295", "E-GEOD-175759", "E-GEOD-73953"]:
    try:
        info = fetch_json(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}")
        # Collect downloadable files
        files = []
        def walk(node):
            if isinstance(node, dict):
                if "files" in node and isinstance(node["files"], list):
                    for f in node["files"]:
                        if isinstance(f, dict) and "path" in f:
                            files.append((f.get("path"), f.get("size")))
                for v in node.values():
                    walk(v)
            elif isinstance(node, list):
                for v in node:
                    walk(v)
        walk(info)
        results["biostudies"][acc] = {"title": info.get("section", {}).get("attributes", []), "n_files": len(files), "sample_files": files[:10]}
        print(f"EBI {acc}: {len(files)} files | sample: {files[:3]}")
    except Exception as e:
        results["biostudies"][acc] = {"error": str(e)}
        print(f"EBI {acc}: ERROR {e}")

# 2. Search EBI BioStudies for IgA vasculitis / HSPN / IgAN PBMC or glomeruli
for q in ["IgA vasculitis", "Henoch-Schonlein", "IgA nephropathy glomeruli", "IgA nephropathy PBMC"]:
    try:
        u = "https://www.ebi.ac.uk/biostudies/api/v1/search?query=" + urllib.parse.quote(q) + "&pageSize=10"
        d = fetch_json(u)
        hits = [{"acc": h.get("accession"), "title": h.get("title"), "type": h.get("type")} for h in d.get("hits", [])]
        results["ebi_search"][q] = hits
        print(f"EBI search '{q}': {d.get('totalHits')} hits | top: {[h['acc'] for h in hits[:5]]}")
    except Exception as e:
        print(f"EBI search '{q}': ERROR {e}")

# 3. Search Zenodo for IgAV / IgAVN / IgAN expression datasets
for q in ["IgA vasculitis", "Henoch-Schonlein nephritis", "IgA nephropathy glomeruli"]:
    try:
        u = "https://zenodo.org/api/records?q=" + urllib.parse.quote(q) + "&size=5"
        d = fetch_json(u)
        hits = []
        for h in d.get("hits", {}).get("hits", []):
            hits.append({
                "id": h.get("id"),
                "title": h.get("metadata", {}).get("title"),
                "files": [(f.get("key"), f.get("size"), f.get("links", {}).get("self")) for f in h.get("files", [])][:5]
            })
        results["zenodo"][q] = hits
        print(f"Zenodo '{q}': {len(hits)} hits")
    except Exception as e:
        print(f"Zenodo '{q}': ERROR {e}")

# 4. AutoDock Vina Windows binary release
try:
    rel = fetch_json("https://api.github.com/repos/ccsb-scripps/AutoDock-Vina/releases/latest")
    assets = [(a["name"], a["size"], a["browser_download_url"]) for a in rel.get("assets", []) if "win" in a["name"].lower()]
    results["vina_release"] = {"tag": rel.get("tag_name"), "win_assets": assets}
    print("Vina latest:", rel.get("tag_name"), assets)
except Exception as e:
    print("Vina release ERROR:", e)

# 5. RCSB PDB metadata check
for pdb_id in ["4KIK", "7QG2", "2OIC", "6NUQ", "5QIN", "7JOV", "8X8X"]:
    try:
        meta = fetch_json(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}")
        title = meta.get("struct", {}).get("title")
        res = meta.get("rcsb_entry_info", {}).get("resolution_combined")
        nonpoly = meta.get("rcsb_entry_info", {}).get("nonpolymer_bound_components")
        results["pdb"][pdb_id] = {"title": title, "resolution": res, "ligands": nonpoly}
        print(f"PDB {pdb_id}: res={res} | ligands={nonpoly} | {str(title)[:70]}")
    except Exception as e:
        print(f"PDB {pdb_id} ERROR:", e)

# 6. PubChem 6 TCM bioactive compounds SMILES & CID check
compounds = ["Astragaloside IV", "Tanshinone IIA", "Baicalin", "Shikonin", "Catalpol", "Triptolide"]
for comp in compounds:
    try:
        u = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(comp)}/property/IsomericSMILES,MolecularWeight,MolecularFormula/JSON"
        d = fetch_json(u)
        props = d["PropertyTable"]["Properties"][0]
        results["pubchem"][comp] = props
        print(f"PubChem {comp}: CID={props['CID']} | MW={props['MolecularWeight']} | {props.get('MolecularFormula')}")
    except Exception as e:
        print(f"PubChem {comp} ERROR:", e)

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(results, f, indent=2, ensure_ascii=False)
print("Saved discovery report:", OUT)
