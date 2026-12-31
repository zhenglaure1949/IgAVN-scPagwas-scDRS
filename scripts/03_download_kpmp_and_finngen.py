import urllib.request
from pathlib import Path
import time

BASE = Path(r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS")
RAW = BASE / "data" / "raw"
RAW.mkdir(parents=True, exist_ok=True)

TARGETS = [
    (
        "kpmp_scRNA_adult_kidney_v1.h5ad",
        "https://datasets.cellxgene.cziscience.com/3ae68468-89f7-4941-a945-f7bae9b2cbea.h5ad",
    ),
    (
        "finngen_R12_N14_HENOCHSCHONLEIN_NEPHRITIS.gz",
        "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_N14_HENOCHSCHONLEIN_NEPHRITIS.gz",
    ),
    (
        "finngen_R12_D3_ALLERGPURPURA.gz",
        "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_D3_ALLERGPURPURA.gz",
    ),
    (
        "finngen_R12_N14_IGA_NEPHROPATHY.gz",
        "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_N14_IGA_NEPHROPATHY.gz",
    ),
]


def download_resumable(url: str, dest: Path, chunk_size: int = 4 * 1024 * 1024):
    if dest.exists() and dest.stat().st_size > 10_000_000:
        print(f"[SKIP] {dest.name} already exists ({dest.stat().st_size / (1024**2):.1f} MB)")
        return

    part = dest.with_suffix(dest.suffix + ".part")
    existing = part.stat().st_size if part.exists() else 0

    headers = {"User-Agent": "Mozilla/5.0"}
    if existing > 0:
        headers["Range"] = f"bytes={existing}-"
        print(f"[RESUME] {dest.name} from {existing / (1024**2):.1f} MB")
    else:
        print(f"[START] {dest.name} <- {url}")

    req = urllib.request.Request(url, headers=headers)
    t0 = time.time()
    with urllib.request.urlopen(req, timeout=60) as resp:
        status = getattr(resp, "status", 200)
        if existing > 0 and status != 206:
            # Server ignored Range; restart cleanly
            existing = 0
            mode = "wb"
        else:
            mode = "ab" if existing > 0 else "wb"

        content_len = resp.headers.get("Content-Length")
        total = existing + int(content_len) if content_len else None

        downloaded = existing
        last_report = existing
        with open(part, mode) as f:
            while True:
                buf = resp.read(chunk_size)
                if not buf:
                    break
                f.write(buf)
                downloaded += len(buf)
                if downloaded - last_report >= 100 * 1024 * 1024:
                    elapsed = max(time.time() - t0, 0.1)
                    speed = (downloaded - existing) / (1024**2) / elapsed
                    pct = f" ({downloaded / total * 100:.1f}%)" if total else ""
                    print(f"  {dest.name}: {downloaded / (1024**2):.1f} MB{pct} @ {speed:.1f} MB/s", flush=True)
                    last_report = downloaded

    part.replace(dest)
    elapsed = max(time.time() - t0, 0.1)
    print(f"[DONE] {dest.name}: {dest.stat().st_size / (1024**2):.1f} MB in {elapsed:.1f}s", flush=True)


if __name__ == "__main__":
    for fname, url in TARGETS:
        download_resumable(url, RAW / fname)
    print("ALL DOWNLOADS COMPLETE")
