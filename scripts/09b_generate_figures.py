import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 150
plt.rcParams["savefig.dpi"] = 300

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
SUMM = os.path.join(BASE, "results", "summary")
FIG_DIR = os.path.join(BASE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

TRAITS = [
    ("D3_ALLERGPURPURA", "IgAV (D3_ALLERGPURPURA\n1,140 cases)", "#2b5c8f"),
    ("N14_HENOCHSCHONLEIN_NEPHRITIS", "IgAVN (N14_HENOCHSCHONLEIN_NEPHRITIS\n126 cases)", "#c0392b"),
    ("N14_IGA_NEPHROPATHY", "IgAN (N14_IGA_NEPHROPATHY\n822 cases)", "#1e8449"),
]

# Load precomputed tables
cells = pd.read_csv(os.path.join(SUMM, "kpmp_pilot_all_traits_singlecell.csv"), index_col=0)
l1 = pd.read_csv(os.path.join(SUMM, "all_traits_subclass_l1_summary.csv"))
l2 = pd.read_csv(os.path.join(SUMM, "all_traits_subclass_l2_master.csv"))
dis = pd.read_csv(os.path.join(SUMM, "all_traits_disease_stratified.csv"))
mp = pd.read_csv(os.path.join(SUMM, "all_traits_top_MP_by_cluster.csv"))

pcc = {
    t[0]: pd.read_csv(os.path.join(BASE, "results", f"scpagwas_{t[0]}", f"{t[0]}_gene_PCC.csv"), index_col=0)
    for t in TRAITS
}

# ==============================================================================
# FIGURE 1: KPMP Adult Kidney UMAP + Single-Cell Polygenic Z-scores (3 traits)
# ==============================================================================
fig = plt.figure(figsize=(16, 13))
gs = gridspec.GridSpec(2, 2, wspace=0.22, hspace=0.24)

lineages = sorted(cells["subclass.l1"].unique())
pal_l1 = sns.color_palette("tab20", n_colors=len(lineages))
color_map_l1 = dict(zip(lineages, pal_l1))

ax_a = fig.add_subplot(gs[0, 0])
for lin in lineages:
    sub = cells[cells["subclass.l1"] == lin]
    ax_a.scatter(
        sub["umap2_1"], sub["umap2_2"], s=4, alpha=0.65,
        color=color_map_l1[lin], label=f"{lin} ({len(sub):,})", rasterized=True
    )
    cx, cy = sub["umap2_1"].median(), sub["umap2_2"].median()
    ax_a.text(cx, cy, lin, fontsize=8.5, fontweight="bold", ha="center", va="center",
              bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=color_map_l1[lin], alpha=0.82, lw=0.8))

ax_a.set_title("A. KPMP Adult Human Kidney Reference (22,876 Cells, 45 Donors)", fontsize=12, fontweight="bold", loc="left", pad=8)
ax_a.set_xlabel("KPMP UMAP-1")
ax_a.set_ylabel("KPMP UMAP-2")
ax_a.legend(loc="lower left", fontsize=7, ncol=2, frameon=True, markerscale=2.5, framealpha=0.88)
sns.despine(ax=ax_a)

panel_specs = [
    (gs[0, 1], "D3_ALLERGPURPURA", "B. IgAV Polygenic Score: Immune Myeloid Axis (89.3% Immune FDR<0.05)", "Immune"),
    (gs[1, 0], "N14_HENOCHSCHONLEIN_NEPHRITIS", "C. IgAVN Polygenic Score: Vascular/Pericyte-Podocyte-EC Axis", "Interstitial"),
    (gs[1, 1], "N14_IGA_NEPHROPATHY", "D. IgAN Polygenic Score: Intercalated/Collecting Duct Axis", "IC"),
]

# Shuffle order slightly or plot sorted by abs Z so high signal cells sit cleanly on top
for gpos, trait, title, top_lin in panel_specs:
    ax = fig.add_subplot(gpos)
    z_vals = cells[f"{trait}_z"].values
    order = np.argsort(z_vals)
    sc_plot = ax.scatter(
        cells["umap2_1"].values[order],
        cells["umap2_2"].values[order],
        c=np.clip(z_vals[order], -6, 6),
        cmap="RdBu_r", vmin=-6, vmax=6, s=4.5, alpha=0.8, rasterized=True
    )
    cbar = plt.colorbar(sc_plot, ax=ax, fraction=0.04, pad=0.02)
    cbar.set_label("scPagwas Z-score (clipped +/-6)", fontsize=8.5)
    n_fdr = int((cells[f"{trait}_fdr"] < 0.05).sum())
    pct_fdr = 100.0 * n_fdr / len(cells)
    top_row = l1[(l1["trait"] == trait) & (l1["subclass.l1"] == top_lin)].iloc[0]
    ax.text(
        0.02, 0.97,
        f"Total FDR<0.05: {n_fdr:,} ({pct_fdr:.1f}%)\nTop lineage ({top_lin}): {top_row['pct_fdr05']:.1f}% FDR<0.05 (mean Z={top_row['mean_z']:+.2f})",
        transform=ax.transAxes, fontsize=8.5, va="top", ha="left",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.9)
    )
    ax.set_title(title, fontsize=11.5, fontweight="bold", loc="left", pad=8)
    ax.set_xlabel("KPMP UMAP-1")
    ax.set_ylabel("KPMP UMAP-2")
    sns.despine(ax=ax)

fig.suptitle("Single-Cell Polygenic Risk Mapping Across Adult Kidney Compartments (FinnGen R12 x KPMP)", fontsize=14.5, fontweight="bold", y=0.995)
fig.savefig(os.path.join(FIG_DIR, "Fig1_UMAP_ThreeTrait_Atlas.png"), bbox_inches="tight")
plt.close(fig)
print("Saved Fig1")

# ==============================================================================
# FIGURE 2: 13 Lineage Bars + Representative 27 Cell Subtype Multi-Metric Heatmap
# ==============================================================================
fig = plt.figure(figsize=(17, 11.5))
gs = gridspec.GridSpec(1, 2, width_ratios=[1.05, 1.45], wspace=0.28)

# 2A: Grouped horizontal bars of % FDR < 0.05 by subclass.l1
ax1 = fig.add_subplot(gs[0, 0])
order_l1 = [
    "Interstitial", "POD", "EC", "PEC", "Immune",
    "IC", "DCT", "PC", "CNT", "PT", "TAL", "ATL/TAL", "DTL"
]
y_idx = np.arange(len(order_l1))
bar_h = 0.25
for idx_t, (t_code, t_lbl, t_col) in enumerate(TRAITS):
    sub_l1 = l1[l1["trait"] == t_code].set_index("subclass.l1").reindex(order_l1)
    vals = sub_l1["pct_fdr05"].values
    short_lbl = t_code.replace("D3_ALLERGPURPURA", "IgAV").replace("N14_HENOCHSCHONLEIN_NEPHRITIS", "IgAVN").replace("N14_IGA_NEPHROPATHY", "IgAN")
    ax1.barh(y_idx + (1 - idx_t) * bar_h, vals, height=bar_h, color=t_col, alpha=0.9, label=short_lbl)
    for k, v in enumerate(vals):
        if v >= 15:
            ax1.text(v + 1.0, y_idx[k] + (1 - idx_t) * bar_h, f"{v:.1f}%", va="center", fontsize=7.5, color=t_col, fontweight="bold")

ax1.set_yticks(y_idx)
n_map = cells["subclass.l1"].value_counts().to_dict()
ax1.set_yticklabels([f"{lin} (n={n_map.get(lin,0):,})" for lin in order_l1], fontsize=9.5, fontweight="bold")
ax1.invert_yaxis()
ax1.set_xlim(0, 105)
ax1.set_xlabel("% Single Cells with Background-Corrected FDR < 0.05", fontsize=10, fontweight="bold")
ax1.set_title("A. Orthogonal Lineage Enrichment (% FDR < 0.05)", fontsize=12, fontweight="bold", loc="left", pad=8)
ax1.grid(axis="x", linestyle="--", alpha=0.35)
ax1.legend(loc="lower right", frameon=True, fontsize=9.5)
sns.despine(ax=ax1)

# 2B: Representative 27 cell subtypes across Vascular/Glomerular, Immune, and Tubular compartments
ax2 = fig.add_subplot(gs[0, 1])
rep_subtypes = [
    # IgAVN-prioritized resident vascular/glomerular/stromal niches
    "VSMC-P", "REN", "dVSMC", "MC", "MyoF", "FIB", "EC-GC", "cycEC", "dEC-PTC", "EC-PTC", "POD", "PEC",
    # IgAV-prioritized immune niches & PL/MAST
    "MON", "ncMON", "cycMNP", "MDC", "cDC", "pDC", "MAC-M2", "NKT", "T-REG", "NK1", "cycT", "MAST", "PL",
    # IgAN-prioritized tubular/collecting niches
    "CNT-IC-A", "CNT-PC", "IC-B", "IC-A", "PC", "DCT1", "PT-S3", "M-TAL"
]
trait_order = ["D3_ALLERGPURPURA", "N14_HENOCHSCHONLEIN_NEPHRITIS", "N14_IGA_NEPHROPATHY"]
trait_short = ["IgAV\n(1,140 cases)", "IgAVN\n(126 cases)", "IgAN\n(822 cases)"]

sub_l2 = l2[l2["celltype_clean"].isin(rep_subtypes)].copy()
sub_l2["neglog10_mp"] = -np.log10(np.clip(sub_l2["merged_p"].values, 1e-15, 1.0))

for xi, t_code in enumerate(trait_order):
    t_df = sub_l2[sub_l2["trait"] == t_code].set_index("celltype_clean").reindex(rep_subtypes)
    y_pos = np.arange(len(rep_subtypes))
    colors = np.clip(t_df["neglog10_mp"].values, 0, 12)
    sizes = 25 + 3.2 * t_df["pct_fdr05"].values
    sc_dot = ax2.scatter(
        np.full(len(rep_subtypes), xi), y_pos,
        c=colors, s=sizes, cmap="YlOrRd", vmin=0, vmax=12, edgecolors="#333333", linewidths=0.6
    )
    # Mark Bootstrap heritability regression significance (* bp<0.05, ** bp<0.005)
    for yi, (_, row) in enumerate(t_df.iterrows()):
        bp = row.get("bp_value", 1.0)
        if pd.notna(bp) and bp < 0.005:
            ax2.text(xi + 0.23, yi, "**", va="center", ha="left", fontsize=9.5, fontweight="bold", color="#1a1a1a")
        elif pd.notna(bp) and bp < 0.05:
            ax2.text(xi + 0.23, yi, "*", va="center", ha="left", fontsize=9.5, fontweight="bold", color="#555555")

# Group separators
ax2.axhline(11.5, color="#888888", linestyle="--", lw=1.0)
ax2.axhline(24.5, color="#888888", linestyle="--", lw=1.0)
ax2.text(2.58, 5.5, "Glomerular &\nMicrovascular\n(IgAVN Peak)", fontsize=8.5, fontweight="bold", color="#c0392b", va="center")
ax2.text(2.58, 18.0, "Myeloid &\nAdaptive Immune\n(IgAV Peak)", fontsize=8.5, fontweight="bold", color="#2b5c8f", va="center")
ax2.text(2.58, 28.5, "Tubular &\nCollecting Duct\n(IgAN Peak)", fontsize=8.5, fontweight="bold", color="#1e8449", va="center")

ax2.set_xticks(range(3))
ax2.set_xticklabels(trait_short, fontsize=10, fontweight="bold")
ax2.set_xlim(-0.55, 3.25)
ax2.set_yticks(range(len(rep_subtypes)))
ax2.set_yticklabels(rep_subtypes, fontsize=8.5, fontweight="bold")
ax2.invert_yaxis()
cbar2 = plt.colorbar(sc_dot, ax=ax2, fraction=0.035, pad=0.03)
cbar2.set_label("-log10(Merged Cell-Type P)", fontsize=9)
ax2.set_title("B. Fine Subtype Enrichment (Color: Merged P | Size: % FDR<0.05 | */**: Boot P<0.05/0.005)", fontsize=11, fontweight="bold", loc="left", pad=8)
ax2.grid(axis="both", linestyle=":", alpha=0.3)
sns.despine(ax=ax2)

fig.suptitle("Cross-Disease Comparison of Causal Cellular Niches: IgAV vs IgAVN vs IgAN", fontsize=14, fontweight="bold", y=0.99)
fig.savefig(os.path.join(FIG_DIR, "Fig2_CellType_Comparison_DotHeatmap.png"), bbox_inches="tight")
plt.close(fig)
print("Saved Fig2")

# ==============================================================================
# FIGURE 3: Cross-Trait Subtype Scatter & Top PCC Driver Genes Comparison
# ==============================================================================
fig = plt.figure(figsize=(17, 10.5))
gs = gridspec.GridSpec(2, 3, height_ratios=[1.0, 1.15], hspace=0.35, wspace=0.28)

piv_z = l2.pivot(index="celltype_clean", columns="trait", values="mean_z")
piv_l1 = l2[["celltype_clean", "subclass.l1"]].drop_duplicates().set_index("celltype_clean")["subclass.l1"]

scatter_pairs = [
    ("D3_ALLERGPURPURA", "N14_IGA_NEPHROPATHY", "IgAV Mean Z", "IgAN Mean Z", "A. IgAV vs IgAN Across 57 Subtypes"),
    ("D3_ALLERGPURPURA", "N14_HENOCHSCHONLEIN_NEPHRITIS", "IgAV Mean Z", "IgAVN Mean Z", "B. IgAV vs IgAVN Across 57 Subtypes"),
    ("N14_IGA_NEPHROPATHY", "N14_HENOCHSCHONLEIN_NEPHRITIS", "IgAN Mean Z", "IgAVN Mean Z", "C. IgAN vs IgAVN Across 57 Subtypes"),
]
highlight_cells = {
    "VSMC-P", "dVSMC", "REN", "MC", "MyoF", "POD", "EC-GC", "PEC",
    "MON", "ncMON", "cDC", "pDC", "MAC-M2", "CNT-IC-A", "IC-B", "IC-A", "DCT1"
}

for idx_s, (tx, ty, xl, yl, ttl) in enumerate(scatter_pairs):
    ax = fig.add_subplot(gs[0, idx_s])
    xv, yv = piv_z[tx], piv_z[ty]
    r_val = xv.corr(yv)
    for lin in lineages:
        idx_c = piv_l1[piv_l1 == lin].index
        ax.scatter(xv.loc[idx_c], yv.loc[idx_c], s=48, color=color_map_l1[lin], alpha=0.85, edgecolors="white", lw=0.5)
    for ct in highlight_cells:
        if ct in xv.index:
            x0, y0 = xv.loc[ct], yv.loc[ct]
            if abs(x0) > 2.5 or abs(y0) > 2.0:
                ax.text(x0 + 0.12, y0 + 0.08, ct, fontsize=7.2, fontweight="bold", alpha=0.9)
    ax.axhline(0, color="#999999", lw=0.8, ls="--")
    ax.axvline(0, color="#999999", lw=0.8, ls="--")
    ax.text(0.96, 0.94, f"Pearson r = {r_val:.3f}\n(57 subtypes)", transform=ax.transAxes,
            va="top", ha="right", fontsize=9, fontweight="bold", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.92))
    ax.set_xlabel(xl, fontsize=9.5, fontweight="bold")
    ax.set_ylabel(yl, fontsize=9.5, fontweight="bold")
    ax.set_title(ttl, fontsize=10.5, fontweight="bold", loc="left")
    sns.despine(ax=ax)

# Bottom row: Top 15 PCC genes per trait (sorted by weight_pcc descending; finite bar shows PCC, text shows adj_p)
for idx_g, (t_code, _, t_col) in enumerate(TRAITS):
    ax = fig.add_subplot(gs[1, idx_g])
    df_g = pcc[t_code].sort_values(["weight_pcc", "PCC"], ascending=[False, False]).head(15)
    y_g = np.arange(len(df_g))
    ax.barh(y_g, df_g["PCC"].values, color=t_col, alpha=0.88, height=0.68)
    ax.set_yticks(y_g)
    ax.set_yticklabels(df_g.index.tolist(), fontsize=9, fontweight="bold")
    ax.invert_yaxis()
    max_pcc = df_g["PCC"].max()
    ax.set_xlim(0, max_pcc * 1.48)
    for k, (gname, row) in enumerate(df_g.iterrows()):
        padj = row["adj_pvalue"]
        p_txt = "<1e-300" if padj == 0 else f"{padj:.1e}"
        ax.text(row["PCC"] + max_pcc * 0.02, k, f"r={row['PCC']:.2f} ({p_txt})", va="center", fontsize=7.2)
    short_t = {"D3_ALLERGPURPURA": "D. IgAV Top 15 PCC Genes",
               "N14_HENOCHSCHONLEIN_NEPHRITIS": "E. IgAVN Top 15 PCC Genes",
               "N14_IGA_NEPHROPATHY": "F. IgAN Top 15 PCC Genes"}[t_code]
    ax.set_title(short_t, fontsize=11, fontweight="bold", loc="left")
    ax.set_xlabel("Gene-TRS Pearson Correlation (PCC)", fontsize=9.5)
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    sns.despine(ax=ax)

fig.suptitle("Divergent Cell-Type Z-Score Correlations & Top Trait-Relevant Driver Genes", fontsize=14, fontweight="bold", y=0.99)
fig.savefig(os.path.join(FIG_DIR, "Fig3_Genes_Venn_Scatter_Rank.png"), bbox_inches="tight")
plt.close(fig)
print("Saved Fig3")

# ==============================================================================
# FIGURE 4: Disease-State Stratification & IgAVN Resident Niche KEGG Pathways
# ==============================================================================
fig = plt.figure(figsize=(19.5, 7.8))
gs = gridspec.GridSpec(1, 2, width_ratios=[1.0, 1.15], wspace=0.95)

# 4A: Heatmap of % FDR<0.05 by Disease State (Normal, AKI, CKD) for IgAVN & IgAN & IgAV key compartments
ax4a = fig.add_subplot(gs[0, 0])
dis_pairs = [
    ("D3_ALLERGPURPURA", "IgAV", "Immune"),
    ("D3_ALLERGPURPURA", "IgAV", "PEC"),
    ("D3_ALLERGPURPURA", "IgAV", "EC"),
    ("N14_HENOCHSCHONLEIN_NEPHRITIS", "IgAVN", "Interstitial"),
    ("N14_HENOCHSCHONLEIN_NEPHRITIS", "IgAVN", "POD"),
    ("N14_HENOCHSCHONLEIN_NEPHRITIS", "IgAVN", "EC"),
    ("N14_HENOCHSCHONLEIN_NEPHRITIS", "IgAVN", "PEC"),
    ("N14_IGA_NEPHROPATHY", "IgAN", "IC"),
    ("N14_IGA_NEPHROPATHY", "IgAN", "DCT"),
    ("N14_IGA_NEPHROPATHY", "IgAN", "PT"),
]
dis_order = ["normal", "acute kidney injury", "chronic kidney disease"]
dis_labels = ["Normal\n(18 donors)", "AKI\n(12 donors)", "CKD\n(15 donors)"]
mat_dis = np.zeros((len(dis_pairs), 3))
row_lbls = []
for ri, (tc, ts, lin) in enumerate(dis_pairs):
    row_lbls.append(f"{ts} | {lin}")
    for ci, dv in enumerate(dis_order):
        hit = dis[(dis["trait"] == tc) & (dis["subclass.l1"] == lin) & (dis["disease"] == dv)]
        mat_dis[ri, ci] = hit["pct_fdr05"].values[0] if len(hit) > 0 else np.nan

sns.heatmap(
    mat_dis, annot=True, fmt=".1f", cmap="YlGnBu", vmin=0, vmax=95,
    xticklabels=dis_labels, yticklabels=row_lbls, linewidths=0.8, linecolor="white",
    cbar_kws={"label": "% Single Cells with FDR < 0.05"}, ax=ax4a
)
ax4a.axhline(3, color="#222222", lw=1.8)
ax4a.axhline(7, color="#222222", lw=1.8)
ax4a.set_title("A. Susceptibility Persistence Across Kidney Disease States", fontsize=11.5, fontweight="bold", loc="left", pad=10)
ax4a.tick_params(axis="y", labelsize=9.5)

# 4B: IgAVN Key Resident Niche KEGG Heritability Pathways (Cluster x Pathway)
ax4b = fig.add_subplot(gs[0, 1])
igavn_mp = mp[mp["trait"] == "N14_HENOCHSCHONLEIN_NEPHRITIS"].copy()
# Focus on top biologically coherent vascular/glomerular signaling & cytoskeletal hits directly observed
focus_clusters = ["VSMC-P", "dVSMC", "MC", "EC-GC", "POD", "PEC"]
sub_mp = igavn_mp[igavn_mp["cluster"].isin(focus_clusters)].copy()
# Pick top 3 non-duplicate pathways per focus cluster sorted by p_val_adj
picked = sub_mp.sort_values(["p_val_adj", "avg_log2FC"], ascending=[True, False]).groupby("cluster").head(3)
picked = picked.sort_values(["cluster", "p_val_adj"]).reset_index(drop=True)

# Clean human-verified KEGG labels using ID + observed top driver genes from sample_genes
def format_pathway_lbl(row):
    top_g = ",".join(str(row["sample_genes"]).split(",")[:3])
    return f"{row['cluster']} | {row['gene']} ({top_g})"

picked["lbl"] = picked.apply(format_pathway_lbl, axis=1)
picked["neglog10_padj"] = -np.log10(np.clip(picked["p_val_adj"].values, 1e-200, 1.0))

y_mp = np.arange(len(picked))
sc_mp = ax4b.scatter(
    picked["neglog10_padj"].values, y_mp,
    s=40 + 4.5 * picked["top1000_overlap"].values,
    c=np.clip(picked["avg_log2FC"].values, 0, 8),
    cmap="magma_r", vmin=0.5, vmax=8.0, edgecolors="#222222", lw=0.6
)
ax4b.set_yticks(y_mp)
ax4b.set_yticklabels(picked["lbl"].values, fontsize=8.5, fontweight="bold")
ax4b.invert_yaxis()
ax4b.set_xlabel("-log10(Wilcoxon Adjusted P for Pathway Heritability)", fontsize=9.5, fontweight="bold")
ax4b.set_title("B. IgAVN Niche-Specific KEGG Heritability Modules (Size: Top-1000 Gene Hits)", fontsize=11, fontweight="bold", loc="left", pad=10)
ax4b.grid(axis="x", linestyle="--", alpha=0.35)
cbar4 = plt.colorbar(sc_mp, ax=ax4b, fraction=0.04, pad=0.03)
cbar4.set_label("Mean log2FC vs Other Niches", fontsize=8.5)
sns.despine(ax=ax4b)

fig.suptitle("Clinical Disease-State Stratification & IgAVN Glomerular/Microvascular KEGG Modules", fontsize=13.5, fontweight="bold", y=1.01)
fig.savefig(os.path.join(FIG_DIR, "Fig4_DiseaseState_Pathway_Mechanism.png"), bbox_inches="tight")
plt.close(fig)
print("Saved Fig4")
print("ALL 4 FIGURES GENERATED SUCCESSFULLY IN:", FIG_DIR)
