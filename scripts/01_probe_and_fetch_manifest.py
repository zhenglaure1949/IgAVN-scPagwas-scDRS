import gzip
import json
import os
import urllib.request
from pathlib import Path

BASE = Path(r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS")
RAW = BASE / "data" / "raw"
RAW.mkdir(parents=True, exist_ok=True)


def fetch(url: str, dest: Path, timeout: int = 30):
    print(f"Downloading -> {dest.name} from {url}")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        total = resp.headers.get("Content-Length")
        data = resp.read()
        dest.write_bytes(data)
        print(f"  OK: {len(data):,} bytes (Content-Length={total})")


# 1. Fetch GSE127136 count matrix (~15 MB)
geo_url = "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE127136&format=file&file=GSE127136%5Fproject%5FIgA%5Fnephropathy%5Fcounts%2Ecsv%2Egz"
geo_dest = RAW / "GSE127136_project_IgA_nephropathy_counts.csv.gz"
if not geo_dest.exists():
    try:
        fetch(geo_url, geo_dest, timeout=60)
    except Exception as e:
        print("  GEO download error:", e)
else:
    print("  Already exists:", geo_dest)

# 2. Fetch FinnGen R12 manifest (~1-2 MB) to find exact endpoint names & URLs
manifest_url = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv"
manifest_dest = RAW / "finngen_R12_manifest.tsv"
if not manifest_dest.exists():
    try:
        fetch(manifest_url, manifest_dest, timeout=30)
    except Exception as e:
        print("  FinnGen manifest error:", e)

if manifest_dest.exists():
    lines = manifest_dest.read_text(encoding="utf-8", errors="replace").splitlines()
    print("FinnGen R12 manifest lines:", len(lines))
    if lines:
        print("Header:", lines[0])
        keywords = ["HENOCH", "PURPURA", "ALLERGPURPURA", "IGA_NEPHR", "NEPHRITIS", "GLOMERULONEPHRITIS"]
        matches = []
        for line in lines[1:]:
            up = line.upper()
            if any(k in up for k in keywords):
                matches.append(line)
        (RAW / "finngen_r12_renal_matches.tsv").write_text("\n".join([lines[0]] + matches), encoding="utf-8")
        print(f"Matched {len(matches)} FinnGen R12 endpoints:")
        for m in matches[:25]:
            cols = m.split("\t")
            print("  ", " | ".join(cols[:6]))

# 3. Also test Open Targets GraphQL API for FINNGEN_R12_N14_HENOCHSCHONLEIN_NEPHRITIS metadata
ot_url = "https://api.platform.opentargets.org/api/v4/graphql"
query = {
    "query": """
    query {
      study(studyId: "FINNGEN_R12_N14_HENOCHSCHONLEIN_NEPHRITIS") {
        studyId
        traitFromSource
        nCases
        nControls
        summarystatsLocation
      }
    }
    """
}
try:
    req = urllib.request.Request(
        ot_url,
        data=json.dumps(query).encode("utf-8"),
        headers={"Content-Type": "application/json", "User-Agent": "Mozilla/5.0"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=20) as resp:
        res = json.loads(resp.read().decode("utf-8"))
        print("Open Targets study metadata:", json.dumps(res, ensure_ascii=False))
except Exception as e:
    print("Open Targets query error:", e)
