import os
import subprocess

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
GPL_DIR = os.path.join(BASE, "data", "raw", "cohorts", "gpl")
os.makedirs(GPL_DIR, exist_ok=True)

files = [
    ("Homo_sapiens.gene_info.gz", "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"),
    ("GPL4133.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL4nnn/GPL4133/annot/GPL4133.annot.gz"),
    ("GPL96.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz"),
    ("GPL571.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL571/annot/GPL571.annot.gz"),
]

for fn, url in files:
    dst = os.path.join(GPL_DIR, fn)
    if os.path.exists(dst) and os.path.getsize(dst) > 10000:
        with open(dst, "rb") as f:
            if f.read(2) == b"\x1f\x8b":
                print(f"{fn}: cached bytes={os.path.getsize(dst)}", flush=True)
                continue
    # Try primary URL; for GPL4133 fallback to soft.gz if annot.gz missing
    r = subprocess.run(["curl.exe", "-sSL", "--retry", "3", "--max-time", "90", "-o", dst, url], capture_output=True, text=True)
    ok = os.path.exists(dst) and os.path.getsize(dst) > 10000 and open(dst, "rb").read(2) == b"\x1f\x8b"
    if not ok and "GPL" in fn:
        if os.path.exists(dst):
            os.remove(dst)
        gpl = fn.split(".")[0]
        pref = "GPLnnn" if len(gpl.replace("GPL","")) <= 3 else "GPL" + gpl.replace("GPL","")[:-3] + "nnn"
        surl = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{pref}/{gpl}/soft/{gpl}_family.soft.gz"
        dst = os.path.join(GPL_DIR, f"{gpl}_family.soft.gz")
        subprocess.run(["curl.exe", "-sSL", "--retry", "3", "--max-time", "120", "-o", dst, surl], capture_output=True, text=True)
    print(f"{os.path.basename(dst)}: bytes={os.path.getsize(dst) if os.path.exists(dst) else 0}", flush=True)
