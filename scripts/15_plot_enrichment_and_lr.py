import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import networkx as nx
import seaborn as sns

plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 150
plt.rcParams["savefig.dpi"] = 300

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
ENR_DIR = os.path.join(BASE, "results", "enrichment")
LR_DIR = os.path.join(BASE, "results", "cellchat_lr")
FIG_DIR = os.path.join(BASE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

# ==============================================================================
# FIGURE 5: 4-Database Core Driver Gene & Cross-Disease Bridge Enrichment
# ==============================================================================
enr = pd.read_csv(os.path.join(ENR_DIR, "significant_fdr05_ora_enrichment.tsv"), sep="\t")

def clean_term(db, name):
    s = str(name)
    for pref in ["GOBP_", "REACTOME_"]:
        if s.startswith(pref):
            s = s[len(pref):]
    s = s.replace("_", " ").title()
    s = s.replace("Tca Cycle", "TCA Cycle").replace("Atp ", "ATP ").replace("Cgmp Pkg", "cGMP-PKG").replace("Gtpases", "GTPases")
    s = s.replace("Nf Kb", "NF-kB").replace("Tgf Beta", "TGF-beta").replace("Tgf ", "TGF-").replace("Hmox1", "HMOX1")
    s = s.replace("Q6", "motif Q6").replace("Q4", "motif Q4").replace("Q2", "motif Q2").replace("Target Genes", "Targets")
    if len(s) > 36:
        s = s[:33] + "..."
    return f"[{db.replace('TF_Targets','TFT')}] {s}"

# Curate top physiological/signaling enriched terms per gene set (exact observed rows)
picked_specs = {
    "IgAV_Top200": [
        ("KEGG", "Phagocytosis"),
        ("KEGG", "Antigen processing and presentation"),
        ("KEGG", "Hematopoietic cell lineage"),
        ("GO_BP", "GOBP_LEUKOCYTE_CELL_CELL_ADHESION"),
        ("GO_BP", "GOBP_LEUKOCYTE_MEDIATED_IMMUNITY"),
        ("GO_BP", "GOBP_REGULATION_OF_LYMPHOCYTE_ACTIVATION"),
        ("TF_Targets", "ELF1_Q6"),
        ("TF_Targets", "MAML1_TARGET_GENES"),
    ],
    "IgAVN_IgAV_Shared70": [
        ("KEGG", "Tight junction"),
        ("KEGG", "Endocytosis"),
        ("GO_BP", "GOBP_LAMELLIPODIUM_ORGANIZATION"),
        ("GO_BP", "GOBP_RESPONSE_TO_INTERFERON_GAMMA"),
        ("Reactome", "REACTOME_EPHB_MEDIATED_FORWARD_SIGNALING"),
        ("Reactome", "REACTOME_RHO_GTPASES_ACTIVATE_EFFECTORS" if False else "REACTOME_RHO_GTPASES_EFFECTORS"),
        ("Reactome", "REACTOME_SIGNALING_BY_ROBO_RECEPTORS"),
        ("TF_Targets", "PSMB5_TARGET_GENES"),
    ],
    "IgAVN_Unique162": [
        ("KEGG", "Vascular smooth muscle contraction"),
        ("KEGG", "cGMP-PKG signaling pathway"),
        ("KEGG", "Focal adhesion"),
        ("KEGG", "Regulation of actin cytoskeleton"),
        ("GO_BP", "GOBP_SMOOTH_MUSCLE_CONTRACTION"),
        ("GO_BP", "GOBP_RESPONSE_TO_TRANSFORMING_GROWTH_FACTOR_BETA"),
        ("Reactome", "REACTOME_RHO_GTPASES_ACTIVATE_ROCKS"),
        ("TF_Targets", "SRF_C"),
    ],
    "IgAVN_IgAN_Shared173": [
        ("GO_BP", "GOBP_OXIDATIVE_PHOSPHORYLATION"),
        ("GO_BP", "GOBP_ATP_SYNTHESIS_COUPLED_ELECTRON_TRANSPORT"),
        ("Reactome", "REACTOME_CYTOPROTECTION_BY_HMOX1"),
        ("Reactome", "REACTOME_DECTIN_1_MEDIATED_NONCANONICAL_NF_KB_SIGNALING"),
        ("Reactome", "REACTOME_NEGATIVE_REGULATION_OF_NOTCH4_SIGNALING"),
        ("TF_Targets", "ELF5_TARGET_GENES"),
        ("TF_Targets", "RORA_TARGET_GENES"),
    ],
    "IgAN_Top200": [
        ("KEGG", "Oxidative phosphorylation"),
        ("KEGG", "Diabetic cardiomyopathy"),
        ("GO_BP", "GOBP_AEROBIC_RESPIRATION"),
        ("GO_BP", "GOBP_ATP_METABOLIC_PROCESS"),
        ("Reactome", "REACTOME_THE_CITRIC_ACID_TCA_CYCLE_AND_RESPIRATORY_ELECTRON_TRANSPORT"),
        ("Reactome", "REACTOME_COMPLEX_I_BIOGENESIS"),
        ("TF_Targets", "TGACCTTG_SF1_Q6"),
        ("TF_Targets", "ERR1_Q2"),
    ],
}

# Build unified table of picked rows
rows = []
for gs, items in picked_specs.items():
    sub_gs = enr[enr["gene_set"] == gs]
    for db, pname in items:
        hit = sub_gs[(sub_gs["database"] == db) & (sub_gs["pathway_name"] == pname)]
        if len(hit) > 0:
            r = hit.iloc[0].copy()
            r["clean_label"] = clean_term(db, pname)
            rows.append(r)
cur_df = pd.DataFrame(rows)

fig = plt.figure(figsize=(19.5, 16.5))
gs_grid = gridspec.GridSpec(3, 2, hspace=0.38, wspace=0.95)

panel_order = [
    ("IgAV_Top200", "A. IgAV Top-200: Innate Myeloid & Adhesion", "#2b5c8f", (0, 0)),
    ("IgAVN_IgAV_Shared70", "B. IgAV-IgAVN Bridge (70 Genes): Endothelial Barrier", "#8e44ad", (0, 1)),
    ("IgAVN_Unique162", "C. IgAVN-Unique (162 Genes): SRF/TGF-beta/VSMC Axis", "#c0392b", (1, 0)),
    ("IgAVN_IgAN_Shared173", "D. IgAVN-IgAN Bridge (173 Genes): HMOX1/OXPHOS", "#d35400", (1, 1)),
    ("IgAN_Top200", "E. IgAN Top-200: Complex I-V & SF1/ERR1 Axis", "#1e8449", (2, 0)),
]

for gs_key, title, col, (ri, ci) in panel_order:
    ax = fig.add_subplot(gs_grid[ri, ci])
    sub = cur_df[cur_df["gene_set"] == gs_key].copy()
    sub["neglog10_fdr"] = -np.log10(np.clip(sub["fdr"].values, 1e-100, 1.0))
    sub = sub.sort_values("neglog10_fdr", ascending=True)
    y = np.arange(len(sub))
    ax.hlines(y, 0, sub["neglog10_fdr"].values, color=col, lw=2.4, alpha=0.85)
    sc_p = ax.scatter(
        sub["neglog10_fdr"].values, y,
        s=30 + 6.5 * sub["fold_enrichment"].values,
        color=col, edgecolors="#1a1a1a", lw=0.7, zorder=3
    )
    ax.set_yticks(y)
    ax.set_yticklabels(sub["clean_label"].values, fontsize=8.5, fontweight="bold")
    xmax = sub["neglog10_fdr"].max()
    ax.set_xlim(0, xmax * 1.38)
    for idx_y, (_, r) in enumerate(sub.iterrows()):
        ax.text(
            r["neglog10_fdr"] + xmax * 0.03, idx_y,
            f"{int(r['overlap_k'])}/{int(r['pathway_M'])} (FE={r['fold_enrichment']:.1f})",
            va="center", fontsize=7.8, color="#222222"
        )
    ax.set_xlabel("-log10(BH FDR)", fontsize=9, fontweight="bold")
    ax.set_title(title, fontsize=10.5, fontweight="bold", loc="left", pad=8)
    ax.grid(axis="x", linestyle="--", alpha=0.35)
    sns.despine(ax=ax)

# Panel F: Pure GWAS ACAT Top-200 & Key Driver Transcription Factor Matrix
ax_f = fig.add_subplot(gs_grid[2, 1])
tft_terms = ["ELF1_Q6", "MAML1_TARGET_GENES", "PSMB5_TARGET_GENES", "SRF_C", "SRF_Q4", "RORA_TARGET_GENES", "ELF5_TARGET_GENES", "TGACCTTG_SF1_Q6", "ERR1_Q2"]
gs_cols = ["IgAV_Top200", "IgAVN_IgAV_Shared70", "IgAVN_Unique162", "IgAVN_IgAN_Shared173", "IgAN_Top200"]
gs_short = ["IgAV\n200", "Shared\nIgAV-N", "IgAVN\nUniq162", "Shared\nIgAN-N", "IgAN\n200"]
mat_tf = np.zeros((len(tft_terms), len(gs_cols)))
for ti, term in enumerate(tft_terms):
    for gi, gkey in enumerate(gs_cols):
        hit = enr[(enr["gene_set"] == gkey) & (enr["database"] == "TF_Targets") & (enr["pathway_name"] == term)]
        if len(hit) > 0:
            mat_tf[ti, gi] = -np.log10(max(hit["fdr"].values[0], 1e-30))

sns.heatmap(
    mat_tf, annot=True, fmt=".1f", cmap="YlOrRd", vmin=0, vmax=13,
    xticklabels=gs_short,
    yticklabels=[t.replace("_TARGET_GENES", "").replace("TGACCTTG_", "") for t in tft_terms],
    linewidths=0.7, linecolor="white", cbar_kws={"label": "-log10(FDR)"}, ax=ax_f
)
ax_f.set_title("F. Master TF Regulon Specificity Across Disease Axes", fontsize=10.5, fontweight="bold", loc="left", pad=8)
ax_f.tick_params(axis="x", labelsize=8.5)
ax_f.tick_params(axis="y", labelsize=8.5)

fig.suptitle("Four-Database Functional & Master TF Enrichment of Causal Driver Modules (KEGG, GO-BP, Reactome, TFT)", fontsize=14, fontweight="bold", y=0.98)
fig.savefig(os.path.join(FIG_DIR, "Fig5_CoreDriver_Enrichment_MultiDB.png"), bbox_inches="tight")
plt.close(fig)
print("Saved Fig5")

# ==============================================================================
# FIGURE 6: Cell-Cell Communication Network & IgAVN-Driver LR Dynamics
# ==============================================================================
cnt_mat = pd.read_csv(os.path.join(LR_DIR, "lr_sender_receiver_counts.csv"), index_col=0)
wt_mat = pd.read_csv(os.path.join(LR_DIR, "lr_sender_receiver_weights.csv"), index_col=0)
igavn_links = pd.read_csv(os.path.join(LR_DIR, "igavn_driver_linked_lr_interactions.csv"))
dis_delta = pd.read_csv(os.path.join(LR_DIR, "igavn_driver_lr_disease_delta.csv"))

fig = plt.figure(figsize=(21, 13.5))
gs6 = gridspec.GridSpec(2, 2, height_ratios=[1.05, 1.0], wspace=0.72, hspace=0.36)

# 6A: Sender x Receiver Communication Weight Heatmap (18 core renal + immune niches)
ax6a = fig.add_subplot(gs6[0, 0])
core_nodes = ["MyoF", "dVSMC", "VSMC-P", "MC", "FIB", "EC-GC", "cycEC", "POD", "PEC", "MON", "ncMON", "cDC", "MAC-M2", "NKT", "CNT-IC-A", "PT-S3"]
wt_sub = wt_mat.loc[core_nodes, core_nodes]
sns.heatmap(
    wt_sub, cmap="Reds", linewidths=0.4, linecolor="#eeeeee",
    cbar_kws={"label": "Total Significant LR Interaction Weight"}, ax=ax6a
)
ax6a.set_title("A. Directed Cell-Cell Communication Strength (1,000 Permutations, FDR<0.05)", fontsize=11, fontweight="bold", loc="left", pad=8)
ax6a.set_xlabel("Receiver Cell Niche", fontsize=9.5, fontweight="bold")
ax6a.set_ylabel("Sender Cell Niche", fontsize=9.5, fontweight="bold")
ax6a.tick_params(axis="x", rotation=45, labelsize=8.5)
ax6a.tick_params(axis="y", labelsize=8.5)

# 6B: IgAVN-Driver-Linked Signaling Network Graph among Vascular, Glomerular & Myeloid Niches
ax6b = fig.add_subplot(gs6[0, 1])
net_nodes = ["EC-GC", "cycEC", "VSMC-P", "dVSMC", "MC", "MyoF", "FIB", "POD", "PEC", "cDC", "MON", "ncMON", "MAC-M2"]
net_df = igavn_links[igavn_links["sender"].isin(net_nodes) & igavn_links["receiver"].isin(net_nodes)]
edge_agg = net_df.groupby(["sender", "receiver"]).agg(weight=("prod_score", "sum"), n_links=("ligand", "size")).reset_index()

G = nx.DiGraph()
for n in net_nodes:
    G.add_node(n)
for _, r in edge_agg.iterrows():
    if r["sender"] != r["receiver"] and r["n_links"] >= 5:
        G.add_edge(r["sender"], r["receiver"], weight=r["weight"], n_links=r["n_links"])

pos = nx.circular_layout(G)
node_colors = {
    "EC-GC": "#2980b9", "cycEC": "#3498db",
    "VSMC-P": "#c0392b", "dVSMC": "#e74c3c", "MC": "#e67e22", "MyoF": "#d35400", "FIB": "#f39c12",
    "POD": "#8e44ad", "PEC": "#9b59b6",
    "cDC": "#16a085", "MON": "#1abc9c", "ncMON": "#2ecc71", "MAC-M2": "#27ae60",
}
deg_wt = {n: sum(d["weight"] for _, _, d in G.edges(n, data=True)) + sum(d["weight"] for _, _, d in G.in_edges(n, data=True)) for n in net_nodes}
node_sizes = [1250 + 1.8 * deg_wt[n] for n in net_nodes]

nx.draw_networkx_nodes(G, pos, node_color=[node_colors[n] for n in net_nodes], node_size=node_sizes, alpha=0.92, edgecolors="#222222", linewidths=1.2, ax=ax6b)
top_edges = sorted(G.edges(data=True), key=lambda x: x[2]["weight"], reverse=True)[:55]
max_w = max(d["weight"] for _, _, d in top_edges)
for u, v, d in top_edges:
    nx.draw_networkx_edges(
        G, pos, edgelist=[(u, v)], width=0.6 + 3.6 * (d["weight"] / max_w),
        alpha=0.55, edge_color=node_colors[u], connectionstyle="arc3,rad=0.14",
        arrowsize=11, ax=ax6b
    )
nx.draw_networkx_labels(G, pos, font_size=8.0, font_weight="bold", font_color="white", ax=ax6b)
ax6b.set_xlim(-1.26, 1.26)
ax6b.set_ylim(-1.26, 1.26)
ax6b.set_title("B. IgAVN-Driver-Linked Glomerular, Microvascular & Myeloid Interactome", fontsize=11, fontweight="bold", loc="left", pad=8)
ax6b.axis("off")

# 6C: Curated Canonical IgAVN-Driver Ligand-Receptor Dotplot
ax6c = fig.add_subplot(gs6[1, 0])
canon_queries = [
    ("EC-GC", "cDC", "APP", "CD74"),
    ("EC-GC", "ncMON", "APP", "CD74"),
    ("EC-GC", "POD", "IGFBP5", "IGF1"),
    ("POD", "MC", "VEGFA", "NRP1"),
    ("POD", "EC-GC", "VEGFA", "NRP1"),
    ("MyoF", "POD", "COL1A2", "ITGA3_ITGB1"),
    ("MyoF", "MC", "FN1", "ITGA8_ITGB1"),
    ("cycEC", "MC", "FN1", "ITGA8_ITGB1"),
    ("MyoF", "MC", "PDGFA", "PDGFRB"),
    ("EC-GC", "MC", "PDGFD", "PDGFRB"),
    ("dVSMC", "dVSMC", "JAG1", "NOTCH3"),
    ("VSMC-P", "MC", "JAG1", "NOTCH3"),
    ("PEC", "EC-GC", "GDF15", "TGFBR2"),
]
c_rows = []
for s, r, l, rec in canon_queries:
    hit = igavn_links[(igavn_links["sender"] == s) & (igavn_links["receiver"] == r) & (igavn_links["ligand"] == l) & (igavn_links["receptor"] == rec)]
    if len(hit) > 0:
        row = hit.iloc[0]
        c_rows.append({
            "label": f"{s} -> {r} | {l} -> {rec}",
            "prod_score": row["prod_score"],
            "mean_score": row["mean_score"],
            "driver": row["IgAVN_driver_hits"],
        })
cdf = pd.DataFrame(c_rows)
yc = np.arange(len(cdf))
sc_c = ax6c.scatter(
    cdf["prod_score"].values, yc,
    s=80 + 50 * cdf["mean_score"].values,
    c=cdf["mean_score"].values, cmap="viridis", edgecolors="#1a1a1a", lw=0.7
)
ax6c.set_yticks(yc)
ax6c.set_yticklabels(cdf["label"].values, fontsize=8.3, fontweight="bold")
ax6c.invert_yaxis()
ax6c.set_xlim(0, cdf["prod_score"].max() * 1.32)
for k, r in cdf.iterrows():
    ax6c.text(r["prod_score"] + 0.25, k, f"Driver: {r['driver']}", va="center", fontsize=7.8, color="#c0392b", fontweight="bold")
ax6c.set_xlabel("Complex-Aware Interaction Score (L x R)", fontsize=9.5, fontweight="bold")
ax6c.set_title("C. Key IgAVN-Driver-Anchored Vascular & Glomerular LR Axes (All FDR=0.0014)", fontsize=10.8, fontweight="bold", loc="left", pad=8)
ax6c.grid(axis="x", linestyle="--", alpha=0.35)
cbar_c = plt.colorbar(sc_c, ax=ax6c, fraction=0.04, pad=0.02)
cbar_c.set_label("Mean LR Expr", fontsize=8)
sns.despine(ax=ax6c)

# 6D: Disease Escalation (Normal vs AKI vs CKD) for Top Amplified Glomerular/Vascular LR Links
ax6d = fig.add_subplot(gs6[1, 1])
top_dis = dis_delta[dis_delta["sender"].isin(net_nodes) & dis_delta["receiver"].isin(net_nodes)].sort_values("ckd_vs_norm", ascending=False)
# Deduplicate same biological pair to show diverse biological mechanisms
top_dis = top_dis.drop_duplicates(subset=["sender", "receiver", "pair"]).head(12).copy()
top_dis["lbl"] = top_dis["sender"] + " -> " + top_dis["receiver"] + " | " + top_dis["pair"]
heat_d = top_dis[["normal", "acute kidney injury", "chronic kidney disease"]].values
sns.heatmap(
    heat_d, annot=True, fmt=".2f", cmap="YlOrRd",
    xticklabels=["Normal\n(18 donors)", "AKI\n(12 donors)", "CKD\n(15 donors)"],
    yticklabels=top_dis["lbl"].values, linewidths=0.7, linecolor="white",
    cbar_kws={"label": "L x R Interaction Score"}, ax=ax6d
)
ax6d.set_title("D. CKD/AKI Amplification of IgAVN-Driver LR Signaling Across Donors", fontsize=10.8, fontweight="bold", loc="left", pad=8)
ax6d.tick_params(axis="y", labelsize=8.0)

fig.suptitle("KPMP Kidney Niche Interactome & IgAVN-Driver-Linked Signaling Dynamics", fontsize=14.5, fontweight="bold", y=0.98)
fig.savefig(os.path.join(FIG_DIR, "Fig6_CellChat_IgAVN_Communication.png"), bbox_inches="tight")
plt.close(fig)
print("Saved Fig6")
