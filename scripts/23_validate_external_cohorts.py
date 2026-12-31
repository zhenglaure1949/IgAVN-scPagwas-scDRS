import gzip
import os
import re
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
COHORT_DIR = os.path.join(BASE, "data", "raw", "cohorts")
MAT_DIR = os.path.join(COHORT_DIR, "matrices")
GPL_DIR = os.path.join(COHORT_DIR, "gpl")
EMTAB_COUNTS = os.path.join(COHORT_DIR, "files", "E-MTAB-13676", "allCounts.clean.tab")
EMTAB_SDRF = os.path.join(COHORT_DIR, "E-MTAB-13676.sdrf.txt")
E104948_SDRF = os.path.join(COHORT_DIR, "E-GEOD-104948.sdrf.txt")
OUT_DIR = os.path.join(BASE, "results", "external_cohorts")
os.makedirs(OUT_DIR, exist_ok=True)


def load_gene_maps():
    # 1. NCBI Homo_sapiens.gene_info.gz -> Entrez ID & Ensembl ID -> Official HGNC Symbol
    entrez_to_sym = {}
    ensg_to_sym = {}
    sym_canonical = set()
    alias_to_sym = {}
    gi_path = os.path.join(GPL_DIR, "Homo_sapiens.gene_info.gz")
    with gzip.open(gi_path, "rt", encoding="utf-8", errors="replace") as gz:
        for line in gz:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10 or parts[0] != "9606":
                continue
            gid, sym, _, syns, dbx = parts[1], parts[2].strip(), parts[3], parts[4], parts[5]
            if sym and sym != "-":
                entrez_to_sym[gid] = sym
                sym_canonical.add(sym)
                if syns and syns != "-":
                    for s in syns.split("|"):
                        if s not in sym_canonical and s not in alias_to_sym:
                            alias_to_sym[s] = sym
            if dbx and dbx != "-":
                for m in re.findall(r"Ensembl:(ENSG\d+)", dbx):
                    ensg_to_sym[m] = sym

    # Augment Ensembl -> Symbol from local KPMP features.tsv.gz
    feat_path = os.path.join(BASE, "data", "processed", "kpmp_pilot_10x", "features.tsv.gz")
    if os.path.exists(feat_path):
        fdf = pd.read_csv(feat_path, sep="\t", header=None, dtype=str)
        for ens, sym in zip(fdf[0], fdf[1]):
            if str(ens).startswith("ENSG") and pd.notna(sym) and ens not in ensg_to_sym:
                ensg_to_sym[str(ens)] = str(sym)

    return entrez_to_sym, ensg_to_sym, sym_canonical, alias_to_sym


def load_gpl_annot(gpl_id, entrez_to_sym):
    path = os.path.join(GPL_DIR, f"{gpl_id}.annot.gz")
    probe_map = {}
    in_tbl = False
    id_idx, sym_idx, gid_idx = 0, None, None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as gz:
        for line in gz:
            line = line.rstrip("\r\n")
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tbl:
                continue
            parts = line.split("\t")
            if sym_idx is None:
                id_idx = parts.index("ID") if "ID" in parts else 0
                sym_idx = parts.index("Gene symbol") if "Gene symbol" in parts else None
                gid_idx = parts.index("Gene ID") if "Gene ID" in parts else None
                continue
            pid = parts[id_idx].strip()
            sym = parts[sym_idx].strip() if sym_idx is not None and sym_idx < len(parts) else ""
            gid = parts[gid_idx].strip() if gid_idx is not None and gid_idx < len(parts) else ""
            if "///" in sym:
                # Take only if identical after dedup, else ambiguous cross-hybridizing probe
                uniq_s = {x.strip() for x in sym.split("///") if x.strip()}
                sym = list(uniq_s)[0] if len(uniq_s) == 1 else ""
            if not sym and gid and "///" not in gid:
                sym = entrez_to_sym.get(gid, "")
            if sym:
                probe_map[pid] = sym
    return probe_map


def read_geo_series_matrix(fn):
    path = os.path.join(MAT_DIR, fn)
    meta = {}
    hdr = None
    rows = []
    in_tbl = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as gz:
        for line in gz:
            line = line.rstrip("\r\n")
            if line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_tbl:
                parts = [x.strip('"') for x in line.split("\t")]
                if hdr is None:
                    hdr = parts
                else:
                    rows.append(parts)
            elif line.startswith("!Sample_"):
                parts = line.split("\t")
                k = parts[0]
                vals = [x.strip('"') for x in parts[1:]]
                idx = 0
                nk = k
                while nk in meta:
                    idx += 1
                    nk = f"{k}#{idx}"
                meta[nk] = vals
    meta_df = pd.DataFrame(meta)
    mat = pd.DataFrame(rows, columns=hdr).set_index("ID_REF")
    for c in mat.columns:
        mat[c] = pd.to_numeric(mat[c], errors="coerce")
    return meta_df, mat


def map_matrix_to_symbols(mat, id_type, probe_map=None, entrez_to_sym=None):
    if id_type == "entrez_at":
        syms = [entrez_to_sym.get(str(idx).replace("_at", ""), "") for idx in mat.index]
    elif id_type == "entrez_raw":
        syms = [entrez_to_sym.get(str(idx), "") for idx in mat.index]
    elif id_type == "gpl":
        syms = [probe_map.get(str(idx), "") for idx in mat.index]
    elif id_type == "ensg":
        syms = [probe_map.get(str(idx), "") for idx in mat.index]
    else:
        raise ValueError(id_type)
    m2 = mat.copy()
    m2["__sym"] = syms
    m2 = m2[m2["__sym"] != ""].dropna(how="all", subset=mat.columns)
    gene_df = m2.groupby("__sym").mean(numeric_only=True)
    # Check scale (linear intensity vs log2)
    q99 = float(np.nanquantile(gene_df.values, 0.99))
    q01 = float(np.nanquantile(gene_df.values, 0.01))
    did_log2 = False
    if q99 > 40 and q01 >= 0:
        gene_df = np.log2(gene_df.clip(lower=0.0) + 1.0)
        did_log2 = True
    return gene_df, {"n_genes": len(gene_df), "q01": round(q01, 2), "q99": round(q99, 2), "applied_log2": did_log2}


def build_title1_signatures():
    df_igavn = pd.read_csv(os.path.join(BASE, "results", "summary", "N14_HENOCHSCHONLEIN_NEPHRITIS_top200_PCC_genes.csv"))
    df_igav = pd.read_csv(os.path.join(BASE, "results", "summary", "D3_ALLERGPURPURA_top200_PCC_genes.csv"))
    df_igan = pd.read_csv(os.path.join(BASE, "results", "summary", "N14_IGA_NEPHROPATHY_top200_PCC_genes.csv"))

    g_igavn = df_igavn.iloc[:, 0].dropna().astype(str).tolist()
    g_igav = df_igav.iloc[:, 0].dropna().astype(str).tolist()
    g_igan = df_igan.iloc[:, 0].dropna().astype(str).tolist()

    shared_vasc_neph = [g for g in g_igavn if g in set(g_igav)]
    # Exclude generic ribosomal housekeeping genes when checking targeted mechanistic axes cleanly, while also testing raw Top50
    sig = {
        "IgAVN_Top50_Causal": g_igavn[:50],
        "IgAVN_Vascular_Docking_Core": [
            "IKBKB", "IRAK4", "STAT3", "TGFBR2", "ROCK2",
            "PDGFRB", "NOTCH3", "MYH11", "ACTA2", "TAGLN",
            "MYLK", "MYL9", "ITGA8", "ITGB1", "IGFBP5", "NRP1", "MCAM"
        ],
        "IgAV_Myeloid_Vasculitis": [g for g in g_igav[:40] if not g.startswith(("RPL", "RPS"))],
        "IgAV_IgAVN_Shared_Bridge": [g for g in shared_vasc_neph if not g.startswith(("RPL", "RPS"))] if len([g for g in shared_vasc_neph if not g.startswith(("RPL", "RPS"))]) >= 5 else ["CDC42", "PPP1CC", "ARPC5", "IKBKB", "IRAK4", "RAC2", "ITGB2", "MYH11"],
        "IgAN_OXPHOS_Hub": [g for g in g_igan[:40] if not g.startswith(("RPL", "RPS"))],
    }
    return sig


def score_samples_z(gene_df, signatures, already_logfc=False):
    # Remove zero-variance rows
    stds = gene_df.std(axis=1, ddof=1)
    valid = gene_df.loc[stds > 1e-8]
    if already_logfc:
        # For dual-channel log2(Case/Control) arrays, preserve real sign vs 0
        zmat = valid
    else:
        means = valid.mean(axis=1)
        s = valid.std(axis=1, ddof=1)
        zmat = valid.sub(means, axis=0).div(s, axis=0)
    scores = pd.DataFrame(index=gene_df.columns)
    cov_info = {}
    for sname, genes in signatures.items():
        present = [g for g in genes if g in zmat.index]
        cov_info[sname] = f"{len(present)}/{len(genes)}"
        if len(present) >= 3:
            scores[sname] = zmat.loc[present].mean(axis=0)
        else:
            scores[sname] = np.nan
    return scores, cov_info


def two_group_stats(case_vals, ctrl_vals):
    c1 = np.asarray(case_vals, dtype=float)
    c0 = np.asarray(ctrl_vals, dtype=float)
    c1 = c1[~np.isnan(c1)]
    c0 = c0[~np.isnan(c0)]
    u_stat, p_mwu = stats.mannwhitneyu(c1, c0, alternative="two-sided")
    t_stat, p_welch = stats.ttest_ind(c1, c0, equal_var=False)
    # ROC AUC for case > ctrl
    y = np.concatenate([np.ones(len(c1)), np.zeros(len(c0))])
    s = np.concatenate([c1, c0])
    auc = float(roc_auc_score(y, s))
    # Cohen's d (pooled SD)
    sd_pool = np.sqrt(((len(c1) - 1) * np.var(c1, ddof=1) + (len(c0) - 1) * np.var(c0, ddof=1)) / max(len(c1) + len(c0) - 2, 1))
    d = float((np.mean(c1) - np.mean(c0)) / sd_pool) if sd_pool > 0 else 0.0
    return {
        "n_case": len(c1), "n_ctrl": len(c0),
        "case_mean": round(float(np.mean(c1)), 4), "ctrl_mean": round(float(np.mean(c0)), 4),
        "case_median": round(float(np.median(c1)), 4), "ctrl_median": round(float(np.median(c0)), 4),
        "diff_mean": round(float(np.mean(c1) - np.mean(c0)), 4),
        "cohens_d": round(d, 3),
        "roc_auc": round(auc, 3),
        "mwu_p": float(p_mwu),
        "welch_p": float(p_welch),
    }


def extract_gse104948_diag(meta_df):
    # Cross-check E-GEOD-104948.sdrf.txt so unlabeled living donors ("") are accurately resolved
    sdrf = pd.read_csv(E104948_SDRF, sep="\t", dtype=str).fillna("")
    # Map Source Name / Array Data File GSM prefix -> Characteristics[disease]
    gsm_to_dis = {}
    for _, r in sdrf.iterrows():
        m = re.search(r"(GSM\d+)", str(r.get("Array Data File", "")) + " " + str(r.get("Derived Array Data File", "")))
        if m:
            gsm_to_dis[m.group(1)] = r.get("Characteristics[disease]", "")
    labels = []
    for gsm, title, ch1 in zip(
        meta_df["!Sample_geo_accession"],
        meta_df["!Sample_title"],
        meta_df.get("!Sample_characteristics_ch1#1", [""] * len(meta_df))
    ):
        d = ch1.replace("diagnosis:", "").strip()
        if not d:
            sdrf_d = gsm_to_dis.get(gsm, "").strip()
            if sdrf_d == "normal" or "-LD" in title:
                d = "Living Donor"
            else:
                d = sdrf_d or "Unknown"
        labels.append(d)
    return labels


if __name__ == "__main__":
    print("=== 1. Load Reference Maps & Title 1 Signatures ===", flush=True)
    entrez_to_sym, ensg_to_sym, _, _ = load_gene_maps()
    print(f"Loaded maps: Entrez={len(entrez_to_sym)}, Ensembl={len(ensg_to_sym)}", flush=True)
    signatures = build_title1_signatures()
    for k, v in signatures.items():
        print(f"  Signature {k}: {len(v)} genes -> {v[:8]}", flush=True)

    gpl_cache = {g: load_gpl_annot(g, entrez_to_sym) for g in ["GPL10558", "GPL4133", "GPL96"]}
    for g, mp in gpl_cache.items():
        print(f"  GPL {g}: {len(mp)} unambiguous probes mapped", flush=True)

    cohort_results = []
    gene_results = []
    clinical_corr_results = []
    sample_score_records = []

    key_genes_track = [
        "IKBKB", "IRAK4", "STAT3", "TGFBR2", "ROCK2",
        "PDGFRB", "NOTCH3", "MYH11", "ACTA2", "ITGA8", "ITGB1", "IGFBP5", "NRP1",
        "TYROBP", "FCER1G", "SPI1", "ITGB2", "AIF1", "CD74", "NDUFB10", "SDHC"
    ]

    # --- Cohort A1: GSE104948-GPL22945 (ERCB Glomeruli: AAV n=22 vs Living Donors n=18) ---
    print("\n=== 2. Validating Glomerular Cohorts ===", flush=True)
    m_229, mat_229 = read_geo_series_matrix("GSE104948-GPL22945_series_matrix.txt.gz")
    g_229, diag_229 = map_matrix_to_symbols(mat_229, "entrez_at", entrez_to_sym=entrez_to_sym)
    lab_229 = extract_gse104948_diag(m_229)
    m_229["group"] = lab_229
    print("  GSE104948-GPL22945 groups:", pd.Series(lab_229).value_counts().to_dict(), diag_229, flush=True)
    sc_229, cov_229 = score_samples_z(g_229, signatures)

    for grp_name in ["ANCA Associated Vasculitis", "Focal Segmental Glomerular Sclerosis", "Diabetic Nephropathy"]:
        c_idx = m_229.loc[m_229["group"] == grp_name, "!Sample_geo_accession"].tolist()
        ctrl_idx = m_229.loc[m_229["group"] == "Living Donor", "!Sample_geo_accession"].tolist()
        if len(c_idx) < 5 or len(ctrl_idx) < 5:
            continue
        for sname in signatures:
            st = two_group_stats(sc_229.loc[c_idx, sname], sc_229.loc[ctrl_idx, sname])
            cohort_results.append({"cohort": "GSE104948_GPL22945", "tissue": "Glomeruli", "contrast": f"{grp_name} vs LivingDonor", "signature": sname, "coverage": cov_229[sname], **st})
        if grp_name == "ANCA Associated Vasculitis":
            for kg in key_genes_track:
                if kg in g_229.index:
                    st = two_group_stats(g_229.loc[kg, c_idx], g_229.loc[kg, ctrl_idx])
                    gene_results.append({"cohort": "GSE104948_GPL22945", "tissue": "Glomeruli", "contrast": "AAV_Vasculitis vs LivingDonor", "gene": kg, **st})
    # Disease specificity: AAV Vasculitis vs Non-vasculitic Podocytopathies (FSGS + MCD + FSGS/MCD)
    aav_229 = m_229.loc[m_229["group"] == "ANCA Associated Vasculitis", "!Sample_geo_accession"].tolist()
    pod_229 = m_229.loc[m_229["group"].isin(["Focal Segmental Glomerular Sclerosis", "Minimal Change Disease", "Focal Segmental Glomerular Sclerosis/Minimal Change Disease"]), "!Sample_geo_accession"].tolist()
    for sname in signatures:
        st = two_group_stats(sc_229.loc[aav_229, sname], sc_229.loc[pod_229, sname])
        cohort_results.append({"cohort": "GSE104948_GPL22945", "tissue": "Glomeruli", "contrast": "AAV_Vasculitis vs NonVasculitic_Podocytopathy(FSGS+MCD)", "signature": sname, "coverage": cov_229[sname], **st})
    for gsm, grp in zip(m_229["!Sample_geo_accession"], m_229["group"]):
        if grp in ("ANCA Associated Vasculitis", "Living Donor", "Focal Segmental Glomerular Sclerosis", "Minimal Change Disease", "Diabetic Nephropathy"):
            row = {"cohort": "GSE104948_GPL22945", "tissue": "Glomeruli", "sample_id": gsm, "group": grp}
            for sname in signatures:
                row[sname] = sc_229.loc[gsm, sname]
            sample_score_records.append(row)

    # --- Cohort A2: GSE104948-GPL24120 (ERCB Glomeruli: IgAN n=27, SLE n=32 vs LivingDonor/HTN) ---
    m_241, mat_241 = read_geo_series_matrix("GSE104948-GPL24120_series_matrix.txt.gz")
    g_241, diag_241 = map_matrix_to_symbols(mat_241, "entrez_at", entrez_to_sym=entrez_to_sym)
    lab_241 = extract_gse104948_diag(m_241)
    m_241["group"] = lab_241
    print("  GSE104948-GPL24120 groups:", pd.Series(lab_241).value_counts().to_dict(), diag_241, flush=True)
    sc_241, cov_241 = score_samples_z(g_241, signatures)
    # Note GPL24120 only has 3 Living Donors + 2 Tumor Nephrectomy (5 non-immune kidney controls) vs 27 IgAN & 32 SLE; also test IgAN vs Non-proliferative MN (n=21) or HTN (n=15)
    ctrl241_idx = m_241.loc[m_241["group"].isin(["Living Donor", "Tumor Nephrectomy"]), "!Sample_geo_accession"].tolist()
    for grp_name in ["IgA Nephropathy", "Systemic Lupus Erythematosus"]:
        c_idx = m_241.loc[m_241["group"] == grp_name, "!Sample_geo_accession"].tolist()
        for sname in signatures:
            st = two_group_stats(sc_241.loc[c_idx, sname], sc_241.loc[ctrl241_idx, sname])
            cohort_results.append({"cohort": "GSE104948_GPL24120", "tissue": "Glomeruli", "contrast": f"{grp_name} vs NonDiseaseCtrl(n=5)", "signature": sname, "coverage": cov_241[sname], **st})

    # --- Cohort B: GSE108109 (NEPTUNE/ERCB Glomeruli: AAV n=15 vs Living Donor n=6, plus FSGS/MCD/MN) ---
    m_108, mat_108 = read_geo_series_matrix("GSE108109_series_matrix.txt.gz")
    g_108, diag_108 = map_matrix_to_symbols(mat_108, "entrez_at", entrez_to_sym=entrez_to_sym)
    m_108["group"] = [s.replace("Kidney Biopsy from Human ", "").strip() for s in m_108["!Sample_source_name_ch1"]]
    print("  GSE108109 groups:", m_108["group"].value_counts().to_dict(), diag_108, flush=True)
    sc_108, cov_108 = score_samples_z(g_108, signatures)
    ctrl108 = m_108.loc[m_108["group"] == "Living donor", "!Sample_geo_accession"].tolist()
    for grp_name in ["ANCA Associated Vasculitis", "Focal and Segmental Glomerulosclerosis", "Minimal Change Disease", "Membranous Nephropathy"]:
        c_idx = m_108.loc[m_108["group"] == grp_name, "!Sample_geo_accession"].tolist()
        for sname in signatures:
            st = two_group_stats(sc_108.loc[c_idx, sname], sc_108.loc[ctrl108, sname])
            cohort_results.append({"cohort": "GSE108109", "tissue": "Glomeruli", "contrast": f"{grp_name} vs LivingDonor", "signature": sname, "coverage": cov_108[sname], **st})
        if grp_name == "ANCA Associated Vasculitis":
            for kg in key_genes_track:
                if kg in g_108.index:
                    st = two_group_stats(g_108.loc[kg, c_idx], g_108.loc[kg, ctrl108])
                    gene_results.append({"cohort": "GSE108109", "tissue": "Glomeruli", "contrast": "AAV_Vasculitis vs LivingDonor", "gene": kg, **st})
    aav_108 = m_108.loc[m_108["group"] == "ANCA Associated Vasculitis", "!Sample_geo_accession"].tolist()
    nonvasc_108 = m_108.loc[m_108["group"].isin(["Focal and Segmental Glomerulosclerosis", "Minimal Change Disease", "Membranous Nephropathy"]), "!Sample_geo_accession"].tolist()
    for sname in signatures:
        st = two_group_stats(sc_108.loc[aav_108, sname], sc_108.loc[nonvasc_108, sname])
        cohort_results.append({"cohort": "GSE108109", "tissue": "Glomeruli", "contrast": "AAV_Vasculitis vs NonVasculitic_GN(FSGS+MCD+MN)", "signature": sname, "coverage": cov_108[sname], **st})
    for gsm, grp in zip(m_108["!Sample_geo_accession"], m_108["group"]):
        row = {"cohort": "GSE108109", "tissue": "Glomeruli", "sample_id": gsm, "group": grp}
        for sname in signatures:
            row[sname] = sc_108.loc[gsm, sname]
        sample_score_records.append(row)

    # --- Cohort C: GSE93798 (Glomerular IgAN n=20 vs Living Donor Control n=22) ---
    m_937, mat_937 = read_geo_series_matrix("GSE93798_series_matrix.txt.gz")
    g_937, diag_937 = map_matrix_to_symbols(mat_937, "entrez_at", entrez_to_sym=entrez_to_sym)
    m_937["group"] = ["IgAN" if "IgAN" in s else "Control" for s in m_937["!Sample_source_name_ch1"]]
    print("  GSE93798 groups:", m_937["group"].value_counts().to_dict(), diag_937, flush=True)
    sc_937, cov_937 = score_samples_z(g_937, signatures)
    c937 = m_937.loc[m_937["group"] == "IgAN", "!Sample_geo_accession"].tolist()
    k937 = m_937.loc[m_937["group"] == "Control", "!Sample_geo_accession"].tolist()
    for sname in signatures:
        st = two_group_stats(sc_937.loc[c937, sname], sc_937.loc[k937, sname])
        cohort_results.append({"cohort": "GSE93798", "tissue": "Glomeruli", "contrast": "IgAN vs LivingControl", "signature": sname, "coverage": cov_937[sname], **st})
    for kg in key_genes_track:
        if kg in g_937.index:
            st = two_group_stats(g_937.loc[kg, c937], g_937.loc[kg, k937])
            gene_results.append({"cohort": "GSE93798", "tissue": "Glomeruli", "contrast": "IgAN vs LivingControl", "gene": kg, **st})
    for gsm, grp in zip(m_937["!Sample_geo_accession"], m_937["group"]):
        row = {"cohort": "GSE93798", "tissue": "Glomeruli", "sample_id": gsm, "group": grp}
        for sname in signatures:
            row[sname] = sc_937.loc[gsm, sname]
        sample_score_records.append(row)

    # --- Cohort D: GSE37460-GPL14663 (Glomerular IgAN n=27 vs Living Donor n=9 + HTN n=15) ---
    m_374, mat_374 = read_geo_series_matrix("GSE37460-GPL14663_series_matrix.txt.gz")
    g_374, diag_374 = map_matrix_to_symbols(mat_374, "entrez_raw", entrez_to_sym=entrez_to_sym)
    m_374["group"] = [s.replace("Kidney Biopsy from Human ", "").strip() for s in m_374["!Sample_source_name_ch1"]]
    print("  GSE37460-GPL14663 groups:", m_374["group"].value_counts().to_dict(), diag_374, flush=True)
    sc_374, cov_374 = score_samples_z(g_374, signatures)
    k374 = m_374.loc[m_374["group"] == "Healthy Living donor", "!Sample_geo_accession"].tolist()
    for grp_name in ["IgA Nephropathy", "Hypertensive nephropathy"]:
        c_idx = m_374.loc[m_374["group"] == grp_name, "!Sample_geo_accession"].tolist()
        for sname in signatures:
            st = two_group_stats(sc_374.loc[c_idx, sname], sc_374.loc[k374, sname])
            cohort_results.append({"cohort": "GSE37460_GPL14663", "tissue": "Glomeruli", "contrast": f"{grp_name} vs LivingDonor", "signature": sname, "coverage": cov_374[sname], **st})
        if grp_name == "IgA Nephropathy":
            for kg in key_genes_track:
                if kg in g_374.index:
                    st = two_group_stats(g_374.loc[kg, c_idx], g_374.loc[kg, k374])
                    gene_results.append({"cohort": "GSE37460_GPL14663", "tissue": "Glomeruli", "contrast": "IgAN vs LivingDonor", "gene": kg, **st})
    for gsm, grp in zip(m_374["!Sample_geo_accession"], m_374["group"]):
        row = {"cohort": "GSE37460_GPL14663", "tissue": "Glomeruli", "sample_id": gsm, "group": grp}
        for sname in signatures:
            row[sname] = sc_374.loc[gsm, sname]
        sample_score_records.append(row)

    # --- Cohort E: GSE35488 (Renal Tubulointerstitium: IgAN n=25 vs Living Donor n=6) ---
    m_354, mat_354 = read_geo_series_matrix("GSE35488_series_matrix.txt.gz")
    g_354, diag_354 = map_matrix_to_symbols(mat_354, "entrez_raw", entrez_to_sym=entrez_to_sym)
    m_354["group"] = ["IgAN" if "IgAN" in s else "LivingDonor" for s in m_354["!Sample_source_name_ch1"]]
    print("  GSE35488 groups:", m_354["group"].value_counts().to_dict(), diag_354, flush=True)
    sc_354, cov_354 = score_samples_z(g_354, signatures)
    c354 = m_354.loc[m_354["group"] == "IgAN", "!Sample_geo_accession"].tolist()
    k354 = m_354.loc[m_354["group"] == "LivingDonor", "!Sample_geo_accession"].tolist()
    for sname in signatures:
        st = two_group_stats(sc_354.loc[c354, sname], sc_354.loc[k354, sname])
        cohort_results.append({"cohort": "GSE35488", "tissue": "Tubulointerstitium", "contrast": "IgAN vs LivingDonor", "signature": sname, "coverage": cov_354[sname], **st})

    # --- Cohort F: E-MTAB-13676 (PBMC Blood CD14+ Monocytes & Macrophages RNA-seq + eGFR/Creatinine!) ---
    print("\n=== 3. Validating PBMC / Blood / Circulating Myeloid Cohorts + Clinical Traits ===", flush=True)
    counts = pd.read_csv(EMTAB_COUNTS, sep="\t", index_col=0)
    # Match column names cleanly to E-MTAB-13676.sdrf.txt
    sdrf_e = pd.read_csv(EMTAB_SDRF, sep="\t", dtype=str).fillna("")
    # Build CPM log2(CPM+1)
    lib_sizes = counts.sum(axis=0)
    cpm = counts.div(lib_sizes, axis=1) * 1e6
    # Map ENSG -> symbol
    log_cpm, diag_em = map_matrix_to_symbols(np.log2(cpm + 1.0), "ensg", probe_map=ensg_to_sym)
    print("  E-MTAB-13676 counts:", counts.shape, "mapped genes:", log_cpm.shape, flush=True)

    # Match column IDs carefully: notice in counts preview: "1_230_MOMA16_230_CD14beadselectedmonocytes_HC" vs SDRF "1_230_MOMA16_230_MonoHC" -> match by numeric prefix id (`^1_`, `^21_`, etc.)!
    col_by_prefix = {c.split("_")[0]: c for c in log_cpm.columns}
    sdrf_e["col_id"] = [col_by_prefix.get(str(sn).split("_")[0], "") for sn in sdrf_e["Source Name"]]
    matched = sdrf_e[sdrf_e["col_id"] != ""].copy()
    print(f"  E-MTAB-13676 matched samples={len(matched)}/{len(sdrf_e)} | CD14+ Mono={(matched['Characteristics[cell type]']=='CD14+ Monocyte').sum()}", flush=True)

    # Analyze primary freshly isolated CD14+ Monocytes (unique patients, zero in-vitro stimulus pseudoreplication!)
    mono_df = matched[matched["Characteristics[cell type]"] == "CD14+ Monocyte"].copy()
    mono_df["egfr"] = pd.to_numeric(mono_df["Characteristics[egfr]"], errors="coerce")
    mono_df["scr"] = pd.to_numeric(mono_df["Characteristics[serum creatinine]"], errors="coerce")
    mono_df["crp"] = pd.to_numeric(mono_df["Characteristics[crp level blood]"], errors="coerce").replace(-99, np.nan)
    mono_df["monocytes"] = pd.to_numeric(mono_df["Characteristics[monocyte number blood]"], errors="coerce")
    print("  CD14+ Monocyte unique individuals:", mono_df["Characteristics[individual]"].nunique(), "| groups:", mono_df["Characteristics[disease]"].value_counts().to_dict(), flush=True)

    mono_mat = log_cpm[mono_df["col_id"].tolist()]
    sc_mono, cov_mono = score_samples_z(mono_mat, signatures)
    mono_df = mono_df.set_index("col_id").join(sc_mono)

    for grp in ["ANCA_active", "ANCA_remission"]:
        c_idx = mono_df.index[mono_df["Characteristics[disease]"] == grp].tolist()
        k_idx = mono_df.index[mono_df["Characteristics[disease]"] == "normal"].tolist()
        for sname in signatures:
            st = two_group_stats(mono_df.loc[c_idx, sname], mono_df.loc[k_idx, sname])
            cohort_results.append({"cohort": "E-MTAB-13676_CD14Mono", "tissue": "Blood_CD14_Monocyte", "contrast": f"{grp} vs Normal", "signature": sname, "coverage": cov_mono[sname], **st})
        if grp == "ANCA_active":
            for kg in key_genes_track:
                if kg in mono_mat.index:
                    st = two_group_stats(mono_mat.loc[kg, c_idx], mono_mat.loc[kg, k_idx])
                    gene_results.append({"cohort": "E-MTAB-13676_CD14Mono", "tissue": "Blood_CD14_Monocyte", "contrast": "ANCA_active vs Normal", "gene": kg, **st})
    # Also Active vs Remission vasculitis
    act_idx = mono_df.index[mono_df["Characteristics[disease]"] == "ANCA_active"].tolist()
    rem_idx = mono_df.index[mono_df["Characteristics[disease]"] == "ANCA_remission"].tolist()
    for sname in signatures:
        st = two_group_stats(mono_df.loc[act_idx, sname], mono_df.loc[rem_idx, sname])
        cohort_results.append({"cohort": "E-MTAB-13676_CD14Mono", "tissue": "Blood_CD14_Monocyte", "contrast": "ANCA_active vs ANCA_remission", "signature": sname, "coverage": cov_mono[sname], **st})

    # Clinical correlations with eGFR, Serum Creatinine, CRP in CD14+ Monocytes (unique patients)
    for clin_col in ["egfr", "scr", "crp", "monocytes"]:
        valid_c = mono_df[clin_col].dropna().index
        for sname in list(signatures.keys()):
            rho, p_sp = stats.spearmanr(mono_df.loc[valid_c, sname], mono_df.loc[valid_c, clin_col])
            r_p, p_pr = stats.pearsonr(mono_df.loc[valid_c, sname], mono_df.loc[valid_c, clin_col])
            clinical_corr_results.append({"cohort": "E-MTAB-13676_CD14Mono", "clinical_trait": clin_col, "feature": sname, "feature_type": "Signature", "n": len(valid_c), "spearman_rho": round(float(rho), 3), "spearman_p": float(p_sp), "pearson_r": round(float(r_p), 3), "pearson_p": float(p_pr)})
        for kg in key_genes_track:
            if kg in mono_mat.index and mono_mat.loc[kg, valid_c].std() > 0:
                rho, p_sp = stats.spearmanr(mono_mat.loc[kg, valid_c], mono_df.loc[valid_c, clin_col])
                r_p, p_pr = stats.pearsonr(mono_mat.loc[kg, valid_c], mono_df.loc[valid_c, clin_col])
                clinical_corr_results.append({"cohort": "E-MTAB-13676_CD14Mono", "clinical_trait": clin_col, "feature": kg, "feature_type": "Gene", "n": len(valid_c), "spearman_rho": round(float(rho), 3), "spearman_p": float(p_sp), "pearson_r": round(float(r_p), 3), "pearson_p": float(p_pr)})

    # Save CD14+ Monocyte sample-level clinical table for plotting
    mono_out = mono_df[["Characteristics[individual]", "Characteristics[disease]", "Characteristics[clinical subtype]", "egfr", "scr", "crp", "monocytes"] + list(signatures.keys())].copy()
    for kg in ["IKBKB", "IRAK4", "STAT3", "TGFBR2", "ROCK2", "TYROBP", "FCER1G", "SPI1", "ITGB2"]:
        if kg in mono_mat.index:
            mono_out[kg] = mono_mat.loc[kg, mono_out.index]
    mono_out.to_csv(os.path.join(OUT_DIR, "emtab13676_cd14mono_clinical_scores.csv"))

    for col_id, r in mono_df.iterrows():
        row = {"cohort": "E-MTAB-13676_CD14Mono", "tissue": "Blood_CD14_Monocyte", "sample_id": col_id, "group": r["Characteristics[disease]"]}
        for sname in signatures:
            row[sname] = r[sname]
        sample_score_records.append(row)

    # --- Cohort G: GSE58539 (PBMC CD14+ Monocytes in IgAN n=8 vs Healthy Blood Donor n=9) ---
    m_585, mat_585 = read_geo_series_matrix("GSE58539_series_matrix.txt.gz")
    g_585, diag_585 = map_matrix_to_symbols(mat_585, "gpl", probe_map=gpl_cache["GPL10558"])
    m_585["group"] = [s.replace("disease status:", "").strip() for s in m_585["!Sample_characteristics_ch1"]]
    print("  GSE58539 groups:", m_585["group"].value_counts().to_dict(), diag_585, flush=True)
    sc_585, cov_585 = score_samples_z(g_585, signatures)
    c585 = m_585.loc[m_585["group"] == "Affected IgAN", "!Sample_geo_accession"].tolist()
    k585 = m_585.loc[m_585["group"] == "Healthy Blood Donor", "!Sample_geo_accession"].tolist()
    for sname in signatures:
        st = two_group_stats(sc_585.loc[c585, sname], sc_585.loc[k585, sname])
        cohort_results.append({"cohort": "GSE58539", "tissue": "PBMC_CD14_Monocyte", "contrast": "IgAN vs HealthyDonor", "signature": sname, "coverage": cov_585[sname], **st})
    for kg in key_genes_track:
        if kg in g_585.index:
            st = two_group_stats(g_585.loc[kg, c585], g_585.loc[kg, k585])
            gene_results.append({"cohort": "GSE58539", "tissue": "PBMC_CD14_Monocyte", "contrast": "IgAN vs HealthyDonor", "gene": kg, **st})

    # --- Cohort H: GSE14795-GPL96 (Whole Blood IgAN n=12 vs Healthy Subject n=8) ---
    m_147, mat_147 = read_geo_series_matrix("GSE14795-GPL96_series_matrix.txt.gz")
    g_147, diag_147 = map_matrix_to_symbols(mat_147, "gpl", probe_map=gpl_cache["GPL96"])
    m_147["group"] = ["IgAN" if "IgAN" in s else "Healthy" for s in m_147["!Sample_source_name_ch1"]]
    print("  GSE14795-GPL96 groups:", m_147["group"].value_counts().to_dict(), diag_147, flush=True)
    sc_147, cov_147 = score_samples_z(g_147, signatures)
    c147 = m_147.loc[m_147["group"] == "IgAN", "!Sample_geo_accession"].tolist()
    k147 = m_147.loc[m_147["group"] == "Healthy", "!Sample_geo_accession"].tolist()
    for sname in signatures:
        st = two_group_stats(sc_147.loc[c147, sname], sc_147.loc[k147, sname])
        cohort_results.append({"cohort": "GSE14795_GPL96", "tissue": "Whole_Blood", "contrast": "IgAN vs HealthySubject", "signature": sname, "coverage": cov_147[sname], **st})
    for kg in key_genes_track:
        if kg in g_147.index:
            st = two_group_stats(g_147.loc[kg, c147], g_147.loc[kg, k147])
            gene_results.append({"cohort": "GSE14795_GPL96", "tissue": "Whole_Blood", "contrast": "IgAN vs HealthySubject", "gene": kg, **st})

    # --- Cohort I: GSE41744 (PBMC MPA Systemic Vasculitis n=12 vs 17 Healthy Pool + Creatinine/CRP/BVAS) ---
    m_417, mat_417 = read_geo_series_matrix("GSE41744_series_matrix.txt.gz")
    g_417, diag_417 = map_matrix_to_symbols(mat_417, "gpl", probe_map=gpl_cache["GPL4133"])
    print("  GSE41744 MPA PBMCs:", g_417.shape, diag_417, flush=True)
    sc_417_raw, cov_417 = score_samples_z(g_417, signatures, already_logfc=True)

    # Extract MPA serum creatinine, CRP, BVAS total
    scr_417 = []
    crp_417 = []
    bvas_417 = []
    renal_flag = []
    for i in range(len(m_417)):
        s_str = str(m_417["!Sample_characteristics_ch1#13"].iloc[i]).split(":")[-1].strip().split("➝")[-1]
        c_str = str(m_417["!Sample_characteristics_ch1#12"].iloc[i]).split(":")[-1].strip().split("➝")[-1]
        b_str = str(m_417["!Sample_characteristics_ch1#9"].iloc[i]).split(":")[-1].strip()
        man_str = str(m_417["!Sample_characteristics_ch1#4"].iloc[i]).lower() + " " + str(m_417["!Sample_characteristics_ch1#6"].iloc[i]).lower()
        scr_417.append(float(s_str) if re.match(r"^\d+(\.\d+)?$", s_str) else np.nan)
        crp_417.append(float(c_str) if re.match(r"^\d+(\.\d+)?$", c_str) else np.nan)
        if "/" in b_str:
            p1, p2 = b_str.split("/")
            bvas_417.append(float(p1) + float(p2))
        else:
            bvas_417.append(np.nan)
        renal_flag.append("Renal_Involved" if any(k in man_str for k in ["nephritis", "cgn", "hematuria", "hematiuria", "proteinuria", "gn"]) else "NonRenal")

    m_417_clin = pd.DataFrame({
        "sample_id": m_417["!Sample_geo_accession"],
        "scr_mgdl": scr_417, "crp_mgdl": crp_417, "bvas_total": bvas_417, "renal_group": renal_flag
    }).set_index("sample_id").join(sc_417_raw)
    m_417_clin.to_csv(os.path.join(OUT_DIR, "gse41744_mpa_pbmc_clinical_scores.csv"))

    mpa_onesample_rows = []
    for sname in signatures:
        vals = sc_417_raw[sname].dropna().values
        t_res, p_t = stats.ttest_1samp(vals, 0.0)
        w_res, p_w = stats.wilcoxon(vals)
        mpa_onesample_rows.append({
            "cohort": "GSE41744", "tissue": "PBMC", "contrast": "MPA_Vasculitis(n=12) log2FC vs HealthyPool(n=17)",
            "signature": sname, "coverage": cov_417[sname], "n_case": len(vals),
            "mean_log2FC": round(float(np.mean(vals)), 4), "median_log2FC": round(float(np.median(vals)), 4),
            "pct_upregulated": round(float((vals > 0).mean() * 100), 1),
            "ttest_1samp_p": float(p_t), "wilcoxon_1samp_p": float(p_w),
        })
    for kg in key_genes_track:
        if kg in g_417.index:
            vals = g_417.loc[kg].dropna().values
            t_res, p_t = stats.ttest_1samp(vals, 0.0)
            w_res, p_w = stats.wilcoxon(vals)
            gene_results.append({
                "cohort": "GSE41744", "tissue": "PBMC", "contrast": "MPA_Vasculitis log2FC vs HealthyPool",
                "gene": kg, "n_case": len(vals), "n_ctrl": 17,
                "case_mean": round(float(np.mean(vals)), 4), "ctrl_mean": 0.0,
                "case_median": round(float(np.median(vals)), 4), "ctrl_median": 0.0,
                "diff_mean": round(float(np.mean(vals)), 4), "cohens_d": round(float(np.mean(vals) / np.std(vals, ddof=1)), 3) if np.std(vals, ddof=1) > 0 else np.nan,
                "roc_auc": np.nan, "mwu_p": float(p_w), "welch_p": float(p_t),
            })
    for clin_col in ["scr_mgdl", "crp_mgdl", "bvas_total"]:
        vc = m_417_clin[clin_col].dropna().index
        for sname in signatures:
            rho, p_sp = stats.spearmanr(m_417_clin.loc[vc, sname], m_417_clin.loc[vc, clin_col])
            r_p, p_pr = stats.pearsonr(m_417_clin.loc[vc, sname], m_417_clin.loc[vc, clin_col])
            clinical_corr_results.append({"cohort": "GSE41744_MPA_PBMC", "clinical_trait": clin_col, "feature": sname, "feature_type": "Signature", "n": len(vc), "spearman_rho": round(float(rho), 3), "spearman_p": float(p_sp), "pearson_r": round(float(r_p), 3), "pearson_p": float(p_pr)})
        for kg in key_genes_track:
            if kg in g_417.index:
                rho, p_sp = stats.spearmanr(g_417.loc[kg, vc], m_417_clin.loc[vc, clin_col])
                r_p, p_pr = stats.pearsonr(g_417.loc[kg, vc], m_417_clin.loc[vc, clin_col])
                clinical_corr_results.append({"cohort": "GSE41744_MPA_PBMC", "clinical_trait": clin_col, "feature": kg, "feature_type": "Gene", "n": len(vc), "spearman_rho": round(float(rho), 3), "spearman_p": float(p_sp), "pearson_r": round(float(r_p), 3), "pearson_p": float(p_pr)})

    # FDR corrections and Save Outputs
    df_coh = pd.DataFrame(cohort_results)
    df_coh["bh_fdr"] = multipletests(df_coh["mwu_p"].values, method="fdr_bh")[1]
    df_coh.to_csv(os.path.join(OUT_DIR, "external_cohort_signature_validation.csv"), index=False)

    df_mpa = pd.DataFrame(mpa_onesample_rows)
    df_mpa["bh_fdr"] = multipletests(df_mpa["wilcoxon_1samp_p"].values, method="fdr_bh")[1]
    df_mpa.to_csv(os.path.join(OUT_DIR, "gse41744_mpa_onesample_validation.csv"), index=False)

    df_gene = pd.DataFrame(gene_results)
    df_gene["bh_fdr"] = multipletests(df_gene["mwu_p"].values, method="fdr_bh")[1]
    df_gene.to_csv(os.path.join(OUT_DIR, "external_cohort_key_genes_de.csv"), index=False)

    df_clin = pd.DataFrame(clinical_corr_results)
    df_clin["bh_fdr"] = multipletests(df_clin["spearman_p"].fillna(1.0).values, method="fdr_bh")[1]
    df_clin.to_csv(os.path.join(OUT_DIR, "external_cohort_clinical_correlations.csv"), index=False)

    pd.DataFrame(sample_score_records).to_csv(os.path.join(OUT_DIR, "external_cohort_sample_scores.csv"), index=False)

    print("\n=== PRIMARY COHORT SIGNATURE VALIDATION SUMMARY ===")
    primary = df_coh[df_coh["contrast"].str.contains("Vasculitis|IgAN|ANCA_active vs Normal|IgA Nephropathy", regex=True)]
    print(primary[["cohort", "tissue", "contrast", "signature", "n_case", "n_ctrl", "cohens_d", "roc_auc", "mwu_p", "bh_fdr"]].to_string(index=False))
    print("\n=== GSE41744 MPA PBMC ONE-SAMPLE LOG2FC VALIDATION ===")
    print(df_mpa.to_string(index=False))
    print("\n=== TOP CLINICAL CORRELATIONS (|rho| >= 0.45 or p < 0.05) ===")
    sig_clin = df_clin[df_clin["spearman_p"] < 0.05].sort_values("spearman_p")
    print(sig_clin.head(25).to_string(index=False))
