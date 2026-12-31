import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns
from scipy.stats import pearsonr, spearmanr

plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 150
plt.rcParams["savefig.dpi"] = 300

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
SCDRS_DIR = os.path.join(BASE, "results", "scdrs_full_107k")
SUMM_DIR = os.path.join(BASE, "results", "summary")
FIG_DIR = os.path.join(BASE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

meta_107k = pd.read_csv(os.path.join(SCDRS_DIR, "kpmp_full_107k_metadata_umap.csv"), index_col=0)
tb_cells = pd.read_csv(os.path.join(SCDRS_DIR, "scdrs_trackB_cell_summary.csv.gz"), index_col=0)
ta_l1 = pd.read_csv(os.path.join(SCDRS_DIR, "scdrs_all_traits_subclass_l1.csv"))
ta_l2 = pd.read_csv(os.path.join(SCDRS_DIR, "scdrs_all_traits_subclass_l2.csv"))
ta_dis = pd.read_csv(os.path.join(SCDRS_DIR, "scdrs_all_traits_disease.csv"))
tb_l2 = pd.read_csv(os.path.join(SCDRS_DIR, "scdrs_trackB_subclass_l2.csv"))
pg_l2 = pd.read_csv(os.path.join(SUMM_DIR, "all_traits_subclass_l2_master.csv"))

fig = plt.figure(figsize=(19.5, 13.5))
gs = gridspec.GridSpec(2, 2, wspace=0.30, hspace=0.32)

# Panel A: Full 107,344-cell KPMP UMAP colored by Track B IgAVN scDRS norm_score
ax_a = fig.add_subplot(gs[0, 0])
ns_igavn = tb_cells.loc[meta_107k.index, "N14_HENOCHSCHONLEIN_NEPHRITIS__PagwasTop1000_norm_score"] if "N14_HENOCHSCHONLEIN_NEPHRITIS__PagwasTop1000_norm_score" in tb_cells.columns else tb_cells.loc[meta_107k.index, "N14_HENOCHSCHONLEIN_NEPHRITIS_norm_score"]
vals_a = ns_igavn.values
ord_a = np.argsort(vals_a)
sc_a = ax_a.scatter(
    meta_107k["umap2_1"].values[ord_a],
    meta_107k["umap2_2"].values[ord_a],
    c=np.clip(vals_a[ord_a], -4, 5),
    cmap="RdBu_r", vmin=-4, vmax=5, s=1.8, alpha=0.75, rasterized=True
)
cbar_a = plt.colorbar(sc_a, ax=ax_a, fraction=0.04, pad=0.02)
cbar_a.set_label("scDRS Normalized Score (clipped [-4, 5])", fontsize=8.5)
for lin in ["Interstitial", "EC", "POD", "PEC", "Immune", "IC"]:
    sub = meta_107k[meta_107k["subclass.l1"] == lin]
    ax_a.text(
        sub["umap2_1"].median(), sub["umap2_2"].median(), lin,
        fontsize=8.5, fontweight="bold", ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#444444", alpha=0.85, lw=0.7)
    )
fdr_col = "N14_HENOCHSCHONLEIN_NEPHRITIS_fdr"
n_fdr_a = int((tb_cells[fdr_col] < 0.05).sum())
ax_a.text(
    0.02, 0.97,
    f"Full KPMP: 107,344 cells (45 donors)\nCovariate-adjusted FDR<0.05: {n_fdr_a:,} ({100*n_fdr_a/len(meta_107k):.2f}%)\nInterstitial: 97.5% | EC-GC: 87.0% | MC/REN: 100%",
    transform=ax_a.transAxes, va="top", ha="left", fontsize=8.3,
    bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#cccccc", alpha=0.92)
)
ax_a.set_title("A. Full-Atlas (107,344 Cells) Covariate-Adjusted IgAVN scDRS Map", fontsize=11.5, fontweight="bold", loc="left", pad=8)
ax_a.set_xlabel("KPMP UMAP-1")
ax_a.set_ylabel("KPMP UMAP-2")
sns.despine(ax=ax_a)

# Panel B: Cross-Method Concordance (22.8k scPagwas Mean Z vs 107k scDRS Track B MC Z across 57 subtypes)
ax_b = fig.add_subplot(gs[0, 1])
trait_styles = [
    ("D3_ALLERGPURPURA", "IgAV", "#2b5c8f", "o"),
    ("N14_HENOCHSCHONLEIN_NEPHRITIS", "IgAVN", "#c0392b", "s"),
    ("N14_IGA_NEPHROPATHY", "IgAN", "#1e8449", "^"),
]
leg_lines = []
for tc, short, col, mk in trait_styles:
    m = pg_l2[pg_l2["trait"] == tc].merge(tb_l2[tb_l2["trait"] == tc], left_on="celltype_clean", right_on="group")
    pr, _ = pearsonr(m["mean_z"], m["assoc_mcz"])
    sr, _ = spearmanr(m["mean_z"], m["assoc_mcz"])
    ax_b.scatter(m["mean_z"], m["assoc_mcz"], c=col, marker=mk, s=46, alpha=0.82, edgecolors="white", lw=0.5,
                 label=f"{short}: r={pr:.3f}, rho={sr:.3f}")
    # Regression line
    zfit = np.polyfit(m["mean_z"], m["assoc_mcz"], 1)
    xs = np.linspace(m["mean_z"].min(), m["mean_z"].max(), 50)
    ax_b.plot(xs, np.polyval(zfit, xs), color=col, lw=1.6, ls="--", alpha=0.75)

# Label key IgAVN points cleanly
m_igavn = pg_l2[pg_l2["trait"] == "N14_HENOCHSCHONLEIN_NEPHRITIS"].merge(
    tb_l2[tb_l2["trait"] == "N14_HENOCHSCHONLEIN_NEPHRITIS"], left_on="celltype_clean", right_on="group"
)
for ct, dx, dy in [("FIB", -0.35, 1.5), ("dVSMC", -0.8, 1.4), ("VSMC-P", 0.22, -1.2), ("REN", -0.68, -2.2), ("MyoF", 0.22, 0.4), ("MC", 0.22, 0.4), ("EC-GC", 0.22, 0.6), ("POD", 0.22, -1.8)]:
    row = m_igavn[m_igavn["group"] == ct].iloc[0]
    ax_b.text(row["mean_z"] + dx, row["assoc_mcz"] + dy, ct, fontsize=7.8, fontweight="bold", color="#922b21")

ax_b.axhline(0, color="#999999", lw=0.8, ls=":")
ax_b.axvline(0, color="#999999", lw=0.8, ls=":")
ax_b.legend(loc="upper left", frameon=True, fontsize=9, framealpha=0.92)
ax_b.set_xlabel("22,876-Cell scPagwas Mean Z-score", fontsize=9.5, fontweight="bold")
ax_b.set_ylabel("107,344-Cell scDRS Association MC Z (assoc_mcz)", fontsize=9.5, fontweight="bold")
ax_b.set_title("B. Cross-Algorithm Replication Across 57 Subtypes (All P <= 2.5e-10)", fontsize=11.5, fontweight="bold", loc="left", pad=8)
sns.despine(ax=ax_b)

# Panel C: Pure-GWAS Track A (fullGenome + HLA vs nonMHC) across Key Niches & Disease States
ax_c = fig.add_subplot(gs[1, 0])
# Combine key subclass.l1 + disease groups + top nonMHC/fullGenome celltype_clean
ta_rows = []
ta_groups = [
    ("Immune", ta_l1, "Lineage: Immune (15.4k)"),
    ("EC", ta_l1, "Lineage: EC (7.6k)"),
    ("Interstitial", ta_l1, "Lineage: Interstitial (3.3k)"),
    ("cDC", ta_l2, "Subtype: cDC (1.7k)"),
    ("MAC-M2", ta_l2, "Subtype: MAC-M2 (879)"),
    ("EC-GC", ta_l2, "Subtype: EC-GC (1.4k)"),
    ("EC-PTC", ta_l2, "Subtype: EC-PTC (4.1k)"),
    ("PT-S3", ta_l2, "Subtype: PT-S3 (174)"),
    ("M-TAL", ta_l2, "Subtype: M-TAL (1.1k)"),
    ("acute kidney injury", ta_dis, "State: AKI (35.0k)"),
    ("chronic kidney disease", ta_dis, "State: CKD (51.9k)"),
    ("normal", ta_dis, "State: Normal (20.5k)"),
]
cols_ta = [
    ("D3_ALLERGPURPURA", "fullGenome", "IgAV\n(+MHC)"),
    ("N14_HENOCHSCHONLEIN_NEPHRITIS", "fullGenome", "IgAVN\n(+MHC)"),
    ("N14_IGA_NEPHROPATHY", "fullGenome", "IgAN\n(+MHC)"),
    ("D3_ALLERGPURPURA", "nonMHC", "IgAV\n(nonMHC)"),
    ("N14_HENOCHSCHONLEIN_NEPHRITIS", "nonMHC", "IgAVN\n(nonMHC)"),
    ("N14_IGA_NEPHROPATHY", "nonMHC", "IgAN\n(nonMHC)"),
]
mat_ta = np.zeros((len(ta_groups), len(cols_ta)))
annot_ta = np.empty((len(ta_groups), len(cols_ta)), dtype=object)
for ri, (gkey, df_src, glbl) in enumerate(ta_groups):
    for ci, (tr, md, _) in enumerate(cols_ta):
        hit = df_src[(df_src["trait"] == tr) & (df_src["mode"] == md) & (df_src["group"] == gkey)]
        if len(hit) > 0:
            p_val = hit["assoc_mcp"].values[0]
            neglog = -np.log10(p_val)
            mat_ta[ri, ci] = neglog
            star = "***" if p_val < 0.002 else ("**" if p_val < 0.015 else ("*" if p_val < 0.05 else ""))
            annot_ta[ri, ci] = f"{hit['assoc_mcz'].values[0]:.1f}{star}"
        else:
            annot_ta[ri, ci] = ""

sns.heatmap(
    mat_ta, annot=annot_ta, fmt="", cmap="YlOrRd", vmin=0, vmax=3.1,
    xticklabels=[c[2] for c in cols_ta], yticklabels=[g[2] for g in ta_groups],
    linewidths=0.6, linecolor="white", cbar_kws={"label": "-log10(MC Assoc P)"}, ax=ax_c
)
ax_c.axvline(3, color="#222222", lw=1.8)
ax_c.axhline(3, color="#555555", lw=1.2, ls="--")
ax_c.axhline(9, color="#555555", lw=1.2, ls="--")
ax_c.set_title("C. Pure-GWAS Track A scDRS (107k Cells): MHC vs Non-MHC & AKI Activation", fontsize=11, fontweight="bold", loc="left", pad=8)
ax_c.tick_params(axis="x", labelsize=8.5)
ax_c.tick_params(axis="y", labelsize=8.5)

# Panel D: Top 14 IgAVN Subtypes in Full 107,344-cell Track B (assoc_mcz & % FDR < 0.05 + hetero_mcp)
ax_d = fig.add_subplot(gs[1, 1])
top_b = tb_l2[tb_l2["trait"] == "N14_HENOCHSCHONLEIN_NEPHRITIS"].copy()
top_b["pct_fdr05"] = 100.0 * top_b["n_fdr_0.05"] / top_b["n_cell"]
top_b = top_b.sort_values("assoc_mcz", ascending=False).head(14).reset_index(drop=True)
yd = np.arange(len(top_b))
bars = ax_d.barh(yd, top_b["assoc_mcz"].values, color="#c0392b", alpha=0.86, height=0.68)
ax_d.set_yticks(yd)
ax_d.set_yticklabels([f"{r['group']} (n={int(r['n_cell']):,})" for _, r in top_b.iterrows()], fontsize=8.8, fontweight="bold")
ax_d.invert_yaxis()
xmax_d = top_b["assoc_mcz"].max()
ax_d.set_xlim(0, xmax_d * 1.44)
for k, r in top_b.iterrows():
    het_tag = " [het*]" if r["hetero_mcp"] < 0.05 else ""
    ax_d.text(
        r["assoc_mcz"] + 0.6, k,
        f"MC Z={r['assoc_mcz']:.1f} | {r['pct_fdr05']:.1f}% FDR<0.05{het_tag}",
        va="center", fontsize=7.8, fontweight="bold", color="#222222"
    )
ax_d.set_xlabel("Full-Atlas scDRS Association MC Z-score (all assoc_FDR = 0.0036)", fontsize=9.5, fontweight="bold")
ax_d.set_title("D. Top 14 IgAVN Causal Niches Replicated in All 107,344 Cells (*het: Geary P<0.05)", fontsize=10.8, fontweight="bold", loc="left", pad=8)
ax_d.grid(axis="x", linestyle="--", alpha=0.35)
sns.despine(ax=ax_d)

fig.suptitle("Full-Atlas (107,344 KPMP Cells) Orthogonal Validation via Covariate-Adjusted scDRS 1.0.2", fontsize=14.5, fontweight="bold", y=0.985)
fig.savefig(os.path.join(FIG_DIR, "Fig7_scDRS_107k_Orthogonal_Validation.png"), bbox_inches="tight")
plt.close(fig)
print("Saved Fig7 successfully!")
