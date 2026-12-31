import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
RES_DIR = os.path.join(BASE, "results", "external_cohorts")
FIG_DIR = os.path.join(BASE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "SimHei"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "font.size": 9,
})

df_sig = pd.read_csv(os.path.join(RES_DIR, "external_cohort_signature_validation.csv"))
df_samp = pd.read_csv(os.path.join(RES_DIR, "external_cohort_sample_scores.csv"))
df_gene = pd.read_csv(os.path.join(RES_DIR, "external_cohort_key_genes_de.csv"))
df_mpa = pd.read_csv(os.path.join(RES_DIR, "gse41744_mpa_pbmc_clinical_scores.csv"))
df_mpa_1s = pd.read_csv(os.path.join(RES_DIR, "gse41744_mpa_onesample_validation.csv"))
df_emtab = pd.read_csv(os.path.join(RES_DIR, "emtab13676_cd14mono_clinical_scores.csv"))
df_clin = pd.read_csv(os.path.join(RES_DIR, "external_cohort_clinical_correlations.csv"))

fig = plt.figure(figsize=(20.5, 13.8), dpi=300)
gs = fig.add_gridspec(2, 3, height_ratios=[1.05, 1.0], width_ratios=[1.38, 1.0, 1.0], hspace=0.46, wspace=0.33)

# ---------------- PANEL A: Cross-Cohort ROC AUC Heatmap ----------------
axA = fig.add_subplot(gs[0, 0])
sel_contrasts = [
    ("GSE104948_GPL22945", "ANCA Associated Vasculitis vs LivingDonor", "GSE104948 Glom\nAAV vs LD (22/18)"),
    ("GSE104948_GPL22945", "AAV_Vasculitis vs NonVasculitic_Podocytopathy(FSGS+MCD)", "GSE104948 Glom\nAAV vs FSGS+MCD (22/21)"),
    ("GSE108109", "ANCA Associated Vasculitis vs LivingDonor", "GSE108109 Glom\nAAV vs LD (15/6)"),
    ("GSE108109", "AAV_Vasculitis vs NonVasculitic_GN(FSGS+MCD+MN)", "GSE108109 Glom\nAAV vs NonVasc GN (15/90)"),
    ("GSE93798", "IgAN vs LivingControl", "GSE93798 Glom\nIgAN vs LD (20/22)"),
    ("GSE37460_GPL14663", "IgA Nephropathy vs LivingDonor", "GSE37460 Glom\nIgAN vs LD (27/9)"),
    ("GSE35488", "IgAN vs LivingDonor", "GSE35488 Tubulointerst.\nIgAN vs LD (25/6)"),
    ("E-MTAB-13676_CD14Mono", "ANCA_active vs ANCA_remission", "E-MTAB-13676 CD14+\nActive vs Remiss (4/10)"),
]
sig_order = [
    "IgAV_Myeloid_Vasculitis",
    "IgAV_IgAVN_Shared_Bridge",
    "IgAVN_Vascular_Docking_Core",
    "IgAVN_Top50_Causal",
    "IgAN_OXPHOS_Hub",
]
sig_labels = [
    "IgAV Myeloid Vasculitis",
    "IgAV-IgAVN Shared Bridge",
    "IgAVN Vascular Docking Core",
    "IgAVN Top-50 Causal",
    "IgAN OXPHOS Hub",
]

auc_mat = np.zeros((len(sig_order), len(sel_contrasts)))
ann_mat = np.empty((len(sig_order), len(sel_contrasts)), dtype=object)
for j, (coh, con, _) in enumerate(sel_contrasts):
    for i, sname in enumerate(sig_order):
        sub = df_sig[(df_sig["cohort"] == coh) & (df_sig["contrast"] == con) & (df_sig["signature"] == sname)]
        auc = float(sub["roc_auc"].iloc[0])
        fdr = float(sub["bh_fdr"].iloc[0])
        auc_mat[i, j] = auc
        star = "***" if fdr < 0.001 else ("**" if fdr < 0.01 else ("*" if fdr < 0.05 else ""))
        ann_mat[i, j] = f"{auc:.2f}\n{star}" if star else f"{auc:.2f}"

sns.heatmap(
    auc_mat, ax=axA, cmap="RdBu_r", center=0.5, vmin=0.15, vmax=1.0,
    annot=ann_mat, fmt="", annot_kws={"size": 7.8, "weight": "bold"},
    linewidths=0.6, linecolor="white", cbar_kws={"label": "ROC AUC (Case vs Control)", "shrink": 0.8}
)
axA.set_xticks(np.arange(len(sel_contrasts)) + 0.5)
axA.set_xticklabels([x[2] for x in sel_contrasts], rotation=35, ha="right", fontsize=7.5)
axA.set_yticks(np.arange(len(sig_order)) + 0.5)
axA.set_yticklabels(sig_labels, rotation=0, fontsize=8.3, fontweight="bold")
axA.set_title("A. External Cross-Cohort ROC AUC (*FDR<0.05, **<0.01, ***<0.001)", fontsize=9.3, fontweight="bold", loc="left", pad=8)

# ---------------- PANEL B: Glomerular Vasculitis Specificity (GSE104948 & GSE108109) ----------------
axB = fig.add_subplot(gs[0, 1])
subB = df_samp[df_samp["cohort"] == "GSE104948_GPL22945"].copy()
grp_mapB = {
    "Living Donor": "Living\nDonor\n(n=18)",
    "Minimal Change Disease": "MCD/FSGS\nPodocytopathy\n(n=21)",
    "Focal Segmental Glomerular Sclerosis": "MCD/FSGS\nPodocytopathy\n(n=21)",
    "Focal Segmental Glomerular Sclerosis/Minimal Change Disease": "MCD/FSGS\nPodocytopathy\n(n=21)",
    "ANCA Associated Vasculitis": "AAV\nVasculitis\n(n=22)",
}
subB["plot_grp"] = subB["group"].map(grp_mapB)
subB = subB.dropna(subset=["plot_grp"])
orderB = ["Living\nDonor\n(n=18)", "MCD/FSGS\nPodocytopathy\n(n=21)", "AAV\nVasculitis\n(n=22)"]
palB = ["#4DBBD5", "#E69F00", "#DC0000"]

sns.boxplot(data=subB, x="plot_grp", y="IgAV_Myeloid_Vasculitis", hue="plot_grp", order=orderB, palette=palB, legend=False, width=0.52, showfliers=False, ax=axB, boxprops={"alpha": 0.72})
sns.stripplot(data=subB, x="plot_grp", y="IgAV_Myeloid_Vasculitis", order=orderB, color="#222222", size=3.5, alpha=0.75, jitter=0.18, ax=axB)
# Significance brackets
y_top = float(subB["IgAV_Myeloid_Vasculitis"].max())
axB.plot([0, 0, 2, 2], [y_top + 0.30, y_top + 0.38, y_top + 0.38, y_top + 0.30], color="#222222", lw=1.0)
axB.text(1.0, y_top + 0.41, "AUC = 1.000, p = 7.90e-8", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#B22222")
axB.plot([1, 1, 2, 2], [y_top + 0.05, y_top + 0.13, y_top + 0.13, y_top + 0.05], color="#222222", lw=0.9)
axB.text(1.5, y_top + 0.16, "AUC = 0.840, p = 1.43e-4", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#333333")
axB.set_ylim(subB["IgAV_Myeloid_Vasculitis"].min() - 0.25, y_top + 0.78)
axB.set_xlabel("")
axB.set_ylabel("IgAV Myeloid Vasculitis Z-Score", fontsize=8.8)
axB.set_title("B. Glomerular Vasculitis vs Podocytopathy", fontsize=9.4, fontweight="bold", loc="left", pad=8)
sns.despine(ax=axB)

# ---------------- PANEL C: Glomerular IgAN Validation (GSE93798) ----------------
axC = fig.add_subplot(gs[0, 2])
subC = df_samp[df_samp["cohort"] == "GSE93798"].copy()
subC_long = subC.melt(
    id_vars=["group"],
    value_vars=["IgAVN_Vascular_Docking_Core", "IgAVN_Top50_Causal", "IgAV_Myeloid_Vasculitis", "IgAN_OXPHOS_Hub"],
    var_name="Signature", value_name="Score"
)
sig_short = {
    "IgAVN_Vascular_Docking_Core": "Vascular\nDocking",
    "IgAVN_Top50_Causal": "IgAVN\nTop-50",
    "IgAV_Myeloid_Vasculitis": "Myeloid\nVasc.",
    "IgAN_OXPHOS_Hub": "IgAN\nOXPHOS",
}
subC_long["SigLabel"] = subC_long["Signature"].map(sig_short)
sns.boxplot(data=subC_long, x="SigLabel", y="Score", hue="group", palette={"Control": "#4DBBD5", "IgAN": "#E64B35"}, width=0.62, showfliers=False, ax=axC, boxprops={"alpha": 0.78})
sns.stripplot(data=subC_long, x="SigLabel", y="Score", hue="group", dodge=True, palette={"Control": "#1F5A6E", "IgAN": "#8E1B11"}, size=2.8, alpha=0.65, jitter=0.14, ax=axC, legend=False)
# Annotate AUCs above each pair
aucs_c = [("Vascular\nDocking", "AUC=0.96\n***"), ("IgAVN\nTop-50", "AUC=0.96\n***"), ("Myeloid\nVasc.", "AUC=0.91\n***"), ("IgAN\nOXPHOS", "Down\n**")]
for idx, (sl, txt) in enumerate(aucs_c):
    ymax_s = float(subC_long[subC_long["SigLabel"] == sl]["Score"].max())
    axC.text(idx, ymax_s + 0.08, txt, ha="center", va="bottom", fontsize=7.5, fontweight="bold")
axC.set_ylim(subC_long["Score"].min() - 0.2, subC_long["Score"].max() + 0.55)
axC.set_xlabel("")
axC.set_ylabel("Module Z-Score", fontsize=8.8)
axC.set_title("C. Adult Glomerular IgAN Validation (GSE93798, n=42)", fontsize=9.4, fontweight="bold", loc="left", pad=8)
handles, labels = axC.get_legend_handles_labels()
axC.legend(handles[:2], ["Living Control (n=22)", "IgAN (n=20)"], frameon=False, fontsize=7.8, loc="lower left")
sns.despine(ax=axC)

# ---------------- PANEL D: Multi-Cohort Hub Gene Effect Size Dotplot ----------------
axD = fig.add_subplot(gs[1, 0])
genes_plot = [
    "IKBKB", "IRAK4", "STAT3", "TGFBR2", "ROCK2",
    "PDGFRB", "NOTCH3", "ACTA2", "MYH11", "NRP1", "ITGB1",
    "TYROBP", "FCER1G", "SPI1", "ITGB2", "CD74"
]
coh_plot = [
    ("GSE104948_GPL22945", "AAV_Vasculitis vs LivingDonor", "GSE104948\nAAV Glom"),
    ("GSE108109", "AAV_Vasculitis vs LivingDonor", "GSE108109\nAAV Glom"),
    ("GSE93798", "IgAN vs LivingControl", "GSE93798\nIgAN Glom"),
    ("GSE37460_GPL14663", "IgAN vs LivingDonor", "GSE37460\nIgAN Glom"),
    ("GSE41744", "MPA_Vasculitis log2FC vs HealthyPool", "GSE41744\nMPA PBMC"),
    ("GSE58539", "IgAN vs HealthyDonor", "GSE58539\nCD14+ Mono"),
]
d_df = []
for xi, (coh, con, clab) in enumerate(coh_plot):
    for yi, g in enumerate(genes_plot):
        sub = df_gene[(df_gene["cohort"] == coh) & (df_gene["contrast"] == con) & (df_gene["gene"] == g)]
        if len(sub) > 0:
            r = sub.iloc[0]
            pv = max(float(r["mwu_p"]), 1e-8)
            d_df.append({"x": xi, "y": len(genes_plot) - 1 - yi, "gene": g, "clab": clab, "d": np.clip(float(r["cohens_d"]), -2.5, 2.5), "mlogp": -np.log10(pv), "sig": pv < 0.05})
ddf = pd.DataFrame(d_df)
scD = axD.scatter(ddf["x"], ddf["y"], c=ddf["d"], cmap="coolwarm", vmin=-2.2, vmax=2.2, s=np.clip(ddf["mlogp"] * 38, 25, 280), edgecolors=np.where(ddf["sig"], "#111111", "#AAAAAA"), linewidths=np.where(ddf["sig"], 1.1, 0.5))
cbarD = plt.colorbar(scD, ax=axD, shrink=0.8)
cbarD.set_label("Cohen's d (Case vs Control)", fontsize=8)
axD.set_xticks(range(len(coh_plot)))
axD.set_xticklabels([x[2] for x in coh_plot], rotation=30, ha="right", fontsize=7.6)
axD.set_yticks(range(len(genes_plot)))
axD.set_yticklabels(genes_plot[::-1], fontsize=8.0, fontweight="bold")
# Highlight the 5 Vina docking targets on y-axis
for lbl in axD.get_yticklabels():
    if lbl.get_text() in {"IKBKB", "IRAK4", "STAT3", "TGFBR2", "ROCK2"}:
        lbl.set_color("#B22222")
axD.axhline(len(genes_plot) - 5.5, color="#888888", ls="--", lw=0.7, alpha=0.6)
axD.axhline(len(genes_plot) - 11.5, color="#888888", ls="--", lw=0.7, alpha=0.6)
axD.set_xlim(-0.6, len(coh_plot) - 0.4)
axD.set_ylim(-0.6, len(genes_plot) - 0.4)
axD.set_title("D. Driver & Vina Target Effect Sizes Across 6 Cohorts (Black = p<0.05)", fontsize=9.3, fontweight="bold", loc="left", pad=8)
# Subtle size guide on bottom of Panel D title area / inset
for p_val, rad_lbl in [(0.05, "p=0.05"), (1e-4, "p=1e-4"), (1e-7, "p=1e-7")]:
    pass
handlesD = [
    plt.scatter([], [], s=np.clip(-np.log10(0.05)*38, 25, 280), color="#BBBBBB", edgecolors="#111111", lw=0.9, label="p=0.05"),
    plt.scatter([], [], s=np.clip(-np.log10(1e-4)*38, 25, 280), color="#BBBBBB", edgecolors="#111111", lw=0.9, label="1e-4"),
    plt.scatter([], [], s=np.clip(-np.log10(1e-7)*38, 25, 280), color="#BBBBBB", edgecolors="#111111", lw=0.9, label="1e-7"),
]
axD.legend(handles=handlesD, loc="lower right", frameon=True, facecolor="white", framealpha=0.9, fontsize=7.0, title="-log10(P)", title_fontsize=7.0, borderpad=0.35, labelspacing=0.4)
sns.despine(ax=axD)

# ---------------- PANEL E: GSE41744 MPA Vasculitis PBMC Activation & Clinical CRP ----------------
axE = fig.add_subplot(gs[1, 1])
x_crp = np.log10(df_mpa["crp_mgdl"].values + 0.1)
y_stat3 = df_mpa["STAT3"].values if "STAT3" in df_mpa.columns else None
# Read STAT3 directly from GSE41744_series_matrix or plot IgAVN_Vascular_Docking_Core vs CRP & BVAS
y_core = df_mpa["IgAVN_Vascular_Docking_Core"].values
scE = axE.scatter(df_mpa["crp_mgdl"], y_core, c=df_mpa["bvas_total"], cmap="YlOrRd", s=75, edgecolors="#222222", lw=0.9, zorder=3)
m, b = np.polyfit(df_mpa["crp_mgdl"], y_core, 1)
xs = np.linspace(df_mpa["crp_mgdl"].min(), df_mpa["crp_mgdl"].max(), 50)
axE.plot(xs, m * xs + b, color="#B22222", lw=1.6, ls="--", zorder=2)
axE.axhline(0, color="#666666", lw=0.8, ls=":")
cbarE = plt.colorbar(scE, ax=axE, shrink=0.78)
cbarE.set_label("BVAS 2003 Activity Score", fontsize=8)
axE.text(0.05, 0.94, "12/12 (100%) upregulated vs Healthy Pool\nOne-sample Wilcoxon p = 4.88e-04\nCRP corr: rho = +0.776 (p = 0.0030)\nSTAT3 vs CRP: rho = +0.923 (p = 1.9e-5)\nBVAS corr: rho = +0.588 (p = 0.044)", transform=axE.transAxes, va="top", fontsize=7.6, bbox={"boxstyle": "round,pad=0.35", "fc": "#FFF8F6", "ec": "#CCCCCC", "alpha": 0.92})
axE.set_xlabel("Serum C-Reactive Protein (CRP, mg/dL)", fontsize=8.8)
axE.set_ylabel("PBMC Vascular Docking Core (mean log2FC)", fontsize=8.8)
axE.set_title("E. PBMC Vasculitis Activity & CRP (GSE41744)", fontsize=9.4, fontweight="bold", loc="left", pad=8)
sns.despine(ax=axE)

# ---------------- PANEL F: E-MTAB-13676 CD14+ Monocyte eGFR/Scr & Activity Correlations ----------------
axF = fig.add_subplot(gs[1, 2])
dis_pal = {"normal": "#4DBBD5", "ANCA_remission": "#3C5488", "ANCA_active": "#DC0000"}
dis_lab = {"normal": "Healthy Normal (n=6)", "ANCA_remission": "AAV Remission (n=10)", "ANCA_active": "AAV Active (n=4)"}
for grp_k in ["normal", "ANCA_remission", "ANCA_active"]:
    subF = df_emtab[df_emtab["Characteristics[disease]"] == grp_k]
    axF.scatter(subF["egfr"], subF["IgAN_OXPHOS_Hub"], c=dis_pal[grp_k], label=dis_lab[grp_k], s=68, edgecolors="#222222", lw=0.8, zorder=3)
mf, bf = np.polyfit(df_emtab["egfr"], df_emtab["IgAN_OXPHOS_Hub"], 1)
xsf = np.linspace(df_emtab["egfr"].min(), df_emtab["egfr"].max(), 50)
axF.plot(xsf, mf * xsf + bf, color="#222222", lw=1.5, ls="--", zorder=2)
axF.text(0.97, 0.96, "Active vs Remiss: AUC = 0.950 (p = 0.0080)\nOXPHOS vs eGFR: r = -0.486 (p = 0.0297)\nOXPHOS vs Scr: r = +0.700 (p = 5.9e-4)\nCD74 vs Scr: r = -0.751 (p = 1.4e-4)\nSDHC vs eGFR: rho = -0.473 (p = 0.0353)", transform=axF.transAxes, ha="right", va="top", fontsize=7.2, bbox={"boxstyle": "round,pad=0.35", "fc": "#F4F8FB", "ec": "#CCCCCC", "alpha": 0.92})
axF.legend(frameon=False, fontsize=7.6, loc="lower left")
axF.set_ylim(df_emtab["IgAN_OXPHOS_Hub"].min() - 0.15, df_emtab["IgAN_OXPHOS_Hub"].max() + 0.35)
axF.set_xlabel("Patient eGFR (mL/min/1.73 m2)", fontsize=8.8)
axF.set_ylabel("CD14+ Monocyte IgAN_OXPHOS_Hub Z-Score", fontsize=8.8)
axF.set_title("F. Blood Monocyte Activity & eGFR Coupling (E-MTAB-13676)", fontsize=9.3, fontweight="bold", loc="left", pad=8)
sns.despine(ax=axF)

fig.suptitle("External Patient Glomerular, Blood Monocyte, and PBMC Cohort Validation of IgAVN/IgAV/IgAN Causal Axes", fontsize=12.5, fontweight="bold", y=0.985)
out_png = os.path.join(FIG_DIR, "Fig8_External_Cohort_Validation.png")
fig.savefig(out_png, dpi=300, bbox_inches="tight")
plt.close(fig)
print("Saved:", out_png, flush=True)
