import gzip
import math
from pathlib import Path

BASE = Path(r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS")
RAW = BASE / "data" / "raw"
PROC = BASE / "data" / "processed"
PROC.mkdir(parents=True, exist_ok=True)

TRAITS = [
    ("D3_ALLERGPURPURA", "finngen_R12_D3_ALLERGPURPURA.gz"),
    ("N14_HENOCHSCHONLEIN_NEPHRITIS", "finngen_R12_N14_HENOCHSCHONLEIN_NEPHRITIS.gz"),
    ("N14_IGA_NEPHROPATHY", "finngen_R12_N14_IGA_NEPHROPATHY.gz"),
]

VALID_CHROMS = {str(i) for i in range(1, 23)}


def process_finngen(trait: str, fname: str):
    in_path = RAW / fname
    out_path = PROC / f"{trait}_scPagwas_gwas.txt"
    qc_path = PROC / f"{trait}_gwas_qc.txt"

    total = 0
    autosome = 0
    valid_rsid = 0
    common = 0
    p_5e8 = 0
    p_1e5 = 0
    p_1e4 = 0
    seen_rs = set()
    top_hits = []  # (pval, chrom, pos, rsid, gene, beta, se, maf)

    with gzip.open(in_path, "rt", encoding="utf-8") as fin, open(out_path, "w", encoding="utf-8", buffering=1024 * 1024) as fout:
        header = fin.readline().strip().split("\t")
        idx = {c: i for i, c in enumerate(header)}
        i_chr = idx["#chrom"]
        i_pos = idx["pos"]
        i_rs = idx["rsids"]
        i_gene = idx["nearest_genes"]
        i_pval = idx["pval"]
        i_beta = idx["beta"]
        i_se = idx["sebeta"]
        i_af = idx["af_alt"]

        fout.write("chrom pos rsid se beta maf\n")

        for line in fin:
            total += 1
            parts = line.rstrip("\n").split("\t")
            chrom = parts[i_chr]
            if chrom not in VALID_CHROMS:
                continue
            autosome += 1

            rs_raw = parts[i_rs]
            if not rs_raw or rs_raw == "NA" or rs_raw == ".":
                continue
            rsid = rs_raw.split(",")[0].strip()
            if not rsid.startswith("rs"):
                continue
            valid_rsid += 1

            try:
                af = float(parts[i_af])
                beta = float(parts[i_beta])
                se = float(parts[i_se])
                pval = float(parts[i_pval])
            except ValueError:
                continue

            if not (math.isfinite(af) and math.isfinite(beta) and math.isfinite(se) and math.isfinite(pval)):
                continue
            if se <= 0:
                continue

            maf = min(af, 1.0 - af)
            if maf < 0.01:
                continue
            if rsid in seen_rs:
                continue
            seen_rs.add(rsid)
            common += 1

            if pval < 5e-8:
                p_5e8 += 1
            if pval < 1e-5:
                p_1e5 += 1
            if pval < 1e-4:
                p_1e4 += 1
            if pval < 1e-4:
                top_hits.append((pval, chrom, parts[i_pos], rsid, parts[i_gene], beta, se, maf))

            fout.write(f"{chrom} {parts[i_pos]} {rsid} {se:.6g} {beta:.6g} {maf:.6g}\n")

    top_hits.sort(key=lambda x: x[0])
    qc_lines = [
        f"Trait: {trait}",
        f"Total variants: {total:,}",
        f"Autosomal (chr1-22): {autosome:,}",
        f"Valid rsID: {valid_rsid:,}",
        f"Retained unique common SNPs (MAF>=0.01): {common:,}",
        f"Genome-wide significant (P < 5e-8): {p_5e8:,}",
        f"Suggestive (P < 1e-5): {p_1e5:,}",
        f"Nominal (P < 1e-4): {p_1e4:,}",
        "",
        "Top 20 SNPs (by P-value):",
        "pval\tchrom\tpos\trsid\tnearest_genes\tbeta\tse\tmaf",
    ]
    for row in top_hits[:20]:
        qc_lines.append(f"{row[0]:.3e}\t{row[1]}\t{row[2]}\t{row[3]}\t{row[4]}\t{row[5]:.4f}\t{row[6]:.4f}\t{row[7]:.4f}")
    qc_text = "\n".join(qc_lines)
    qc_path.write_text(qc_text, encoding="utf-8")
    print(f"[DONE] {trait}: retained {common:,} SNPs | P<5e-8: {p_5e8} | P<1e-5: {p_1e5} | P<1e-4: {p_1e4}", flush=True)


if __name__ == "__main__":
    for trait, fn in TRAITS:
        process_finngen(trait, fn)
