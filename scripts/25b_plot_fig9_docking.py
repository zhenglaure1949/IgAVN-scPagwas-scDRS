import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
DOCK_DIR = os.path.join(BASE, "results", "docking")
FIG_DIR = os.path.join(BASE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "SimHei"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "font.size": 9,
})

df_redock = pd.read_csv(os.path.join(DOCK_DIR, "native_redock_validation.csv"))
df_dock = pd.read_csv(os.path.join(DOCK_DIR, "tcm_vina_docking_summary.csv"))
df_inter = pd.read_csv(os.path.join(DOCK_DIR, "tcm_vina_interactions.csv"))

fig = plt.figure(figsize=(19.5, 13.5), dpi=300)
gs = fig.add_gridspec(2, 2, height_ratios=[0.95, 1.15], width_ratios=[1.0, 1.25], hspace=0.38, wspace=0.30)

# ---------------- PANEL A: Native Co-Crystal Redocking Validation ----------------
axA = fig.add_subplot(gs[0, 0])
orderA = ["IKBKB", "IRAK4", "TGFBR2", "ROCK2", "STAT3"]
df_r = df_redock.set_index("gene").reindex([g for g in orderA if g in df_redock["gene"].values]).reset_index()
y_pos = np.arange(len(df_r))
colorsA = ["#2E8B57" if r <= 2.0 else "#D95F02" for r in df_r["best_mode_rmsd_A"]]
bars = axA.barh(y_pos, df_r["best_mode_rmsd_A"], color=colorsA, edgecolor="#222222", height=0.55, alpha=0.88)
axA.axvline(2.0, color="#B22222", ls="--", lw=1.4, label="Validation Threshold (2.0 A)")
for idx, row in df_r.iterrows():
    lbl = f" {row['best_mode_rmsd_A']:.3f} A (mode {int(row['best_rmsd_mode'])}) | {row['top1_affinity_kcal']:.2f} kcal/mol"
    axA.text(float(row["best_mode_rmsd_A"]) + 0.04, idx, lbl, va="center", ha="left", fontsize=8.0, fontweight="bold", color="#222222", bbox={"fc": "white", "ec": "none", "alpha": 0.85, "pad": 1.2})
axA.set_yticks(y_pos)
axA.set_yticklabels([f"{r['gene']} ({r['pdb']}/{r['native_ligand']})" for _, r in df_r.iterrows()], fontsize=8.8, fontweight="bold")
axA.invert_yaxis()
xmax_a = max(2.8, float(df_r["best_mode_rmsd_A"].max()) + 1.5)
axA.set_xlim(0, xmax_a)
axA.set_xlabel("Heavy-Atom Coordinate RMSD vs X-Ray Crystal Pose (A)", fontsize=8.8)
axA.set_title("A. Native Co-Crystal Redocking Validation (AutoDock Vina v1.2.7)", fontsize=9.8, fontweight="bold", loc="left", pad=8)
axA.legend(frameon=False, fontsize=8.0, loc="lower right")
sns.despine(ax=axA)

# ---------------- PANEL B: 6 TCM Monomers x 5 IgAVN Targets Binding Affinity Heatmap ----------------
axB = fig.add_subplot(gs[0, 1])
piv_aff = df_dock.pivot(index="tcm_compound", columns="target_gene", values="best_affinity_kcal")
piv_hb = df_dock.pivot(index="tcm_compound", columns="target_gene", values="n_hbonds")
piv_le = df_dock.pivot(index="tcm_compound", columns="target_gene", values="ligand_efficiency")

# Sort compounds by mean affinity (most negative first) and columns by mean affinity
row_ord = piv_aff.mean(axis=1).sort_values(ascending=True).index.tolist()
col_ord = piv_aff.mean(axis=0).sort_values(ascending=True).index.tolist()
piv_aff = piv_aff.loc[row_ord, col_ord]
piv_hb = piv_hb.loc[row_ord, col_ord]
piv_le = piv_le.loc[row_ord, col_ord]

annB = np.empty(piv_aff.shape, dtype=object)
for i in range(piv_aff.shape[0]):
    for j in range(piv_aff.shape[1]):
        val = piv_aff.iloc[i, j]
        hb = int(piv_hb.iloc[i, j])
        le = piv_le.iloc[i, j]
        annB[i, j] = f"{val:.2f}\n({hb} HB, LE {le:.2f})"

sns.heatmap(
    piv_aff.values, ax=axB, cmap="YlGnBu_r", vmin=-10.8, vmax=-5.2,
    annot=annB, fmt="", annot_kws={"size": 7.8, "weight": "bold"},
    linewidths=0.8, linecolor="white",
    cbar_kws={"label": "Vina Binding Energy (kcal/mol)", "shrink": 0.85}
)
# Add PDB & resolution tags to columns and Herb tags to rows
pdb_map = df_dock.set_index("target_gene")["pdb_id"].to_dict()
latin_herbs = {
    "Tanshinone_IIA": "Salviae Milt.",
    "Baicalin": "Scutellariae",
    "Shikonin": "Arnebiae",
    "Catalpol": "Rehmanniae",
    "Triptolide": "Tripterygium",
    "Astragaloside_IV": "Astragali",
}
axB.set_xticks(np.arange(len(col_ord)) + 0.5)
axB.set_xticklabels([f"{c}\n({pdb_map[c]})" for c in col_ord], rotation=0, fontsize=8.8, fontweight="bold")
axB.set_yticks(np.arange(len(row_ord)) + 0.5)
axB.set_yticklabels([f"{r.replace('_', ' ')} ({latin_herbs.get(r, '')})" for r in row_ord], rotation=0, fontsize=8.4, fontweight="bold")
axB.set_title("B. Multi-Target Vina Binding Affinity Matrix (kcal/mol, HBonds & LE)", fontsize=9.8, fontweight="bold", loc="left", pad=8)

# ---------------- PANEL C: Canonical Pocket Residue Engagement Map ----------------
axC = fig.add_subplot(gs[1, 0])
# Select key canonical active-site residues across the 5 crystal structures
canonical_res = [
    ("IKBKB", "LEU21"), ("IKBKB", "THR23"), ("IKBKB", "LYS44"), ("IKBKB", "GLU97"), ("IKBKB", "CYS99"), ("IKBKB", "ASP166"),
    ("IRAK4", "MET192"), ("IRAK4", "TYR264"), ("IRAK4", "MET265"), ("IRAK4", "ASP272"), ("IRAK4", "SER328"), ("IRAK4", "ASP329"),
    ("TGFBR2", "VAL250"), ("TGFBR2", "LYS277"), ("TGFBR2", "PHE327"), ("TGFBR2", "HIS328"), ("TGFBR2", "ASN332"), ("TGFBR2", "ASP397"),
    ("ROCK2", "ARG100"), ("ROCK2", "LYS121"), ("ROCK2", "MET169"), ("ROCK2", "MET172"), ("ROCK2", "ASP218"), ("ROCK2", "ASP232"),
    ("STAT3", "ARG609"), ("STAT3", "SER611"), ("STAT3", "GLU612"), ("STAT3", "SER613"), ("STAT3", "SER636"),
]

# Keep residues observed in interactions with >=1 compound
seen_pairs = set(zip(df_inter["target_gene"], df_inter["residue"]))
active_res = [pair for pair in canonical_res if pair in seen_pairs]
if len(active_res) < 12:
    # Fallback to most frequent HBond/HP residues per target
    top_r = df_inter.groupby(["target_gene", "residue"]).size().sort_values(ascending=False).index.tolist()
    active_res = top_r[:25]

ptsC = []
for yi, comp in enumerate(row_ord[::-1]):
    for xi, (tgt, res) in enumerate(active_res):
        sub_c = df_inter[(df_inter["tcm_compound"] == comp) & (df_inter["target_gene"] == tgt) & (df_inter["residue"] == res)]
        if len(sub_c) > 0:
            has_hb = (sub_c["contact_type"] == "HBond").any()
            min_d = float(sub_c["dist_A"].min())
            ptsC.append({"x": xi, "y": yi, "type": "HBond" if has_hb else "Hydrophobic", "dist": min_d})
cdf = pd.DataFrame(ptsC)
for ctype, clr, mk, sz in [("Hydrophobic", "#4DBBD5", "o", 95), ("HBond", "#DC0000", "D", 105)]:
    sub = cdf[cdf["type"] == ctype]
    axC.scatter(sub["x"], sub["y"], c=clr, marker=mk, s=sz, edgecolors="#222222", linewidths=0.8, label=f"{ctype} (<=3.5A HB / <=4.0A HP)", alpha=0.9)

axC.set_xticks(range(len(active_res)))
axC.set_xticklabels([f"{tgt}:{res}" for tgt, res in active_res], rotation=55, ha="right", fontsize=7.0)
axC.set_yticks(range(len(row_ord)))
axC.set_yticklabels([r.replace("_", " ") for r in row_ord[::-1]], fontsize=8.5, fontweight="bold")
# Draw vertical separators between targets
for xi in range(1, len(active_res)):
    if active_res[xi][0] != active_res[xi - 1][0]:
        axC.axvline(xi - 0.5, color="#888888", ls="--", lw=0.7, alpha=0.6)
axC.set_xlim(-0.7, len(active_res) - 0.3)
axC.set_ylim(-0.6, len(row_ord) - 0.4)
axC.legend(frameon=False, fontsize=7.8, loc="upper right", ncol=2)
axC.set_title("C. Canonical ATP-Hinge / DFG / SH2-pTyr Pocket Contact Map", fontsize=9.8, fontweight="bold", loc="left", pad=8)
sns.despine(ax=axC)

# ---------------- PANEL D: Top Compound Pharmacophore Complementarity & Efficiency ----------------
axD = fig.add_subplot(gs[1, 1])
# Scatter of Ligand Efficiency (x) vs Vina Affinity (y), colored by compound, sized by H-Bonds, annotated for top pairs
comp_pal = {
    "Tanshinone_IIA": "#E64B35",
    "Baicalin": "#3C5488",
    "Shikonin": "#00A087",
    "Triptolide": "#8491B4",
    "Catalpol": "#F39B7F",
    "Astragaloside_IV": "#7E6148",
}
for comp in row_ord:
    sub = df_dock[df_dock["tcm_compound"] == comp]
    axD.scatter(
        sub["ligand_efficiency"], -sub["best_affinity_kcal"],
        s=60 + sub["n_hbonds"] * 28, c=comp_pal.get(comp, "#555555"),
        edgecolors="#222222", lw=0.9, alpha=0.88, label=comp.replace("_", " ")
    )
# Label strongest binders cleanly without overlap
label_specs = {
    ("Tanshinone_IIA", "IKBKB"):    (-52, 14),
    ("Tanshinone_IIA", "TGFBR2"):   (-88, 14),
    ("Tanshinone_IIA", "IRAK4"):    (-68, -22),
    ("Tanshinone_IIA", "ROCK2"):    (12, -16),
    ("Baicalin", "TGFBR2"):         (-35, 16),
    ("Baicalin", "IKBKB"):          (-86, 10),
    ("Baicalin", "ROCK2"):          (14, -4),
    ("Baicalin", "IRAK4"):          (-52, -30),
    ("Astragaloside_IV", "IRAK4"):  (-10, 18),
    ("Shikonin", "TGFBR2"):         (12, 8),
}
for _, row in df_dock.iterrows():
    key = (row["tcm_compound"], row["target_gene"])
    if key in label_specs:
        dx, dy = label_specs[key]
        short_c = row["tcm_compound"].split("_")[0]
        axD.annotate(
            f"{short_c}-{row['target_gene']} ({row['best_affinity_kcal']:.2f})",
            xy=(row["ligand_efficiency"], -row["best_affinity_kcal"]),
            xytext=(dx, dy), textcoords="offset points",
            fontsize=7.3, fontweight="bold", color="#222222",
            arrowprops={"arrowstyle": "-", "lw": 0.65, "color": "#555555"},
            bbox={"fc": "white", "ec": "none", "alpha": 0.72, "pad": 0.6}
        )
axD.axhline(8.0, color="#B22222", ls="--", lw=1.0, alpha=0.7)
axD.axvline(0.30, color="#2E8B57", ls=":", lw=1.1, alpha=0.8)
axD.text(0.50, 8.08, "Strong Binding (-8.0 kcal/mol)", fontsize=7.5, color="#B22222", ha="right")
axD.text(0.304, 4.85, "High LE (>=0.30)", fontsize=7.5, color="#2E8B57", ha="left")
axD.set_xlim(0.07, 0.515)
axD.set_ylim(4.65, 11.45)
axD.set_xlabel("Ligand Efficiency (|-dG| / Heavy Atom Count, kcal/mol/HA)", fontsize=8.8)
axD.set_ylabel("Predicted Binding Strength (-Vina Score, kcal/mol)", fontsize=8.8)
axD.set_title("D. Binding Strength vs Ligand Efficiency (Bubble Size = H-Bonds)", fontsize=9.8, fontweight="bold", loc="left", pad=8)
axD.legend(frameon=False, fontsize=7.8, loc="upper left", ncol=2)
sns.despine(ax=axD)

fig.suptitle("Physics-Based AutoDock Vina v1.2.7 Molecular Docking of TCM Monomers Against Causal IgAVN Targets", fontsize=12.5, fontweight="bold", y=0.985)
out_png = os.path.join(FIG_DIR, "Fig9_TCM_Molecular_Docking.png")
fig.savefig(out_png, dpi=300, bbox_inches="tight")
plt.close(fig)
print("Saved:", out_png, flush=True)
