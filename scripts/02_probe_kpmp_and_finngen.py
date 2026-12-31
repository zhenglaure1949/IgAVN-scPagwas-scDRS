import json
import urllib.request
from pathlib import Path

BASE = Path(r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS")
RAW = BASE / "data" / "raw"
RAW.mkdir(parents=True, exist_ok=True)

# 1. Query CELLxGENE Discover API for KPMP collection bcb61471-2a44-4d00-a0af-ff085512674c
col_url = "https://api.cellxgene.cziscience.com/curation/v1/collections/bcb61471-2a44-4d00-a0af-ff085512674c"
print("=== 1. Probing CZ CELLxGENE KPMP Collection ===")
req = urllib.request.Request(col_url, headers={"User-Agent": "Mozilla/5.0"})
with urllib.request.urlopen(req, timeout=30) as resp:
    col = json.loads(resp.read().decode("utf-8"))

print("Collection:", col.get("name"))
assets_summary = []
for ds in col.get("datasets", []):
    ds_id = ds.get("dataset_id")
    title = ds.get("title")
    cell_cnt = ds.get("cell_count")
    h5ad_assets = [a for a in ds.get("assets", []) if a.get("filetype") == "H5AD"]
    for a in h5ad_assets:
        size_mb = (a.get("filesize") or 0) / (1024 * 1024)
        print(f"  - {ds_id} | {cell_cnt} cells | {size_mb:.1f} MB | {title}")
        print(f"    URL: {a.get('url')}")
        assets_summary.append({
            "dataset_id": ds_id,
            "title": title,
            "cell_count": cell_cnt,
            "filesize_mb": round(size_mb, 2),
            "url": a.get("url"),
        })

(RAW / "kpmp_cellxgene_assets.json").write_text(
    json.dumps(assets_summary, indent=2, ensure_ascii=False), encoding="utf-8"
)

# 2. Probe FinnGen R12 file sizes
print("\n=== 2. Probing FinnGen R12 Summary Stats Sizes ===")
fg_urls = {
    "N14_HENOCHSCHONLEIN_NEPHRITIS": "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_N14_HENOCHSCHONLEIN_NEPHRITIS.gz",
    "D3_ALLERGPURPURA": "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_D3_ALLERGPURPURA.gz",
    "N14_IGA_NEPHROPATHY": "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_N14_IGA_NEPHROPATHY.gz",
}
for code, u in fg_urls.items():
    req = urllib.request.Request(u, method="HEAD", headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=20) as resp:
        sz = int(resp.headers.get("Content-Length") or 0)
        print(f"  - {code}: {sz / (1024 * 1024):.1f} MB | {u}")
