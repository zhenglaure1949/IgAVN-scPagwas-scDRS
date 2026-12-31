import os
import urllib.request

RAW_DIR = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS\data\raw"
os.makedirs(RAW_DIR, exist_ok=True)

url = "https://omnipathdb.org/interactions?datasets=ligrecextra&organisms=9606&genesymbols=1&fields=sources,references,curation_effort,type&format=tsv"
out_path = os.path.join(RAW_DIR, "omnipath_lr_genesymbols_9606.tsv")

print("Downloading OmniPath ligrecextra with HGNC genesymbols ->", out_path)
req = urllib.request.Request(url, headers={"User-Agent": "Python-urllib/IgAVN-Research"})
with urllib.request.urlopen(req, timeout=90) as resp:
    data = resp.read()
with open(out_path, "wb") as f:
    f.write(data)
print(f"SAVED: {len(data):,} bytes")
