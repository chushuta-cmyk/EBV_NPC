"""Script 03: Figure generation (300-dpi panels)."""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch
from matplotlib.gridspec import GridSpec

base = Path(sys.argv[1] if len(sys.argv) > 1 else os.environ.get("BASE_DIR", ".")).resolve()
in_dir = base / "inputs"
static_dir = in_dir / "static_figures"
tdir = base / "tables"
fdir = base / "figures"
fdir.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
})

# ==============================================================================
# Optional precomputed static figure panels (copied if present in inputs/static_figures/)
# ==============================================================================
static_panels = [
    ("figure3_enrichment_n21.png", "Figure4_Enrichment_n21.png"),
    ("figure4_ppi_n21.png", "Figure5_PPI_n21.png"),
    ("supp_fig_s1_n22_audit.png", "SuppFig_S1_Normalization_n22_Audit.png"),
    ("supp_fig_s3_wgcna_n21.png", "SuppFig_S3_WGCNA_n21.png"),
]
copied_static = []
skipped_static = []
for src_name, dst_name in static_panels:
    src_p = static_dir / src_name
    if src_p.exists():
        shutil.copy2(src_p, fdir / dst_name)
        copied_static.append(dst_name)
    else:
        print(f"[SKIPPED] Optional static panel not found: inputs/static_figures/{src_name} (target: figures/{dst_name})")
        skipped_static.append(src_name)

# ==============================================================================
# Figure 1: Study Design and Analytical Scope
# ==============================================================================
fig, ax = plt.subplots(figsize=(11.5, 5.2), dpi=300)
ax.set_xlim(0, 11.5)
ax.set_ylim(0, 5.2)
ax.axis("off")

ax.text(5.75, 4.86, "Study Design and Analytical Scope",
        ha="center", va="center", fontsize=13.0, fontweight="bold", color="#1A202C")
ax.text(5.75, 4.53, "Primary clinical cohort unified on n = 21 biopsies with numeric baseline plasma EBV DNA (GSE224450)",
        ha="center", va="center", fontsize=8.8, color="#4A5568")

tiers = [
    (0.3, 2.55, 2.55, 1.65, "#EBF8FF", "#2B6CB0", "1. Clinical Discovery\nCohort (GSE224450)",
     "• n = 21 numeric EBV DNA\n  (GSM7024424 unclassified)\n• Primary: continuous log10(EBV)\n• Sensitivity: 7,800 copies/mL\n  (uncalibrated vs. IU/mL)\n• Exploratory: ~1,500 gap split\n• BOR, stage, batch & LOO checks"),
    (3.15, 2.55, 2.55, 1.65, "#F0FFF4", "#2F855A", "2. Same-Cohort Immune\n& Network Context",
     "• Panel-background GO & KEGG\n• STRING v12.0 PPI networks\n• Blind rlog WGCNA modules\n• Multi-method deconvolution\n  & LM22 coverage assessment\n• Internal LOOCV restatement\n  (Supplementary Fig. S5)"),
    (6.0, 2.55, 2.55, 1.65, "#FFFAF0", "#C05621", "3. External Survival\n& Epithelial Capacity",
     "• GSE102349 (n = 88, 16 events)\n  Standardized log2 Cox PFS\n  (no EBV DNA; non-ICB cohort)\n• NPC43 scRNA-seq (GSE266679)\n  Untreated epithelial states\n  (expression capacity only,\n  not patient cell origin)"),
    (8.85, 2.55, 2.35, 1.65, "#FFF5F5", "#9B2C2C", "4. Exploratory\nIn Vitro Assays",
     "• TPA (40 ng/mL) NPC43 model\n  (host PKC effect confounded)\n• Condition-level DIA summary\n  (no replicate matrices)\n• 18-plex Luminex outputs\n  (calibration logs unavailable)\n• Small-donor co-culture qPCR"),
]

for x, y, w, h, fc, ec, title, body in tiers:
    box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.06,rounding_size=0.10",
                         facecolor=fc, edgecolor=ec, linewidth=1.6)
    ax.add_patch(box)
    ax.text(x + w/2, y + h - 0.26, title, ha="center", va="center", fontsize=8.3, fontweight="bold", color=ec)
    ax.text(x + 0.11, y + h - 0.57, body, ha="left", va="top", fontsize=6.9, color="#1A202C", linespacing=1.34)

# Arrows connecting workflow layers (contextual links, not independent validation)
for x0 in [2.92, 5.77, 8.62]:
    ax.annotate("", xy=(x0 + 0.20, 3.35), xytext=(x0 - 0.04, 3.35),
                arrowprops=dict(arrowstyle="->", color="#718096", lw=1.4))

# Bottom summary bar: Key Interpretive Boundaries
gbar = FancyBboxPatch((0.3, 0.30), 10.9, 1.80, boxstyle="round,pad=0.06,rounding_size=0.10",
                      facecolor="#F7FAFC", edgecolor="#CBD5E0", linewidth=1.2)
ax.add_patch(gbar)
ax.text(5.75, 1.87, "Key Interpretive Boundaries",
        ha="center", va="center", fontsize=9.2, fontweight="bold", color="#2D3748")
cols = [
    (0.55, "Cutoff & Tail Dependence\n• Continuous EBV DNA: null after FDR\n• 7,800 cp/mL: zero strict DEGs\n• ~1,500 split is post hoc\n• Signal concentrated in 4 biopsies"),
    (3.30, "Stage & Covariate Bounds\n• Stage IVC only in High_CP\n• Restricted subsets remain small\n• Residual stage confounding\n  cannot be excluded"),
    (6.05, "Clinical Response (BOR)\n• Numerically higher PR in low EBV\n• Single-arm trial design\n• Cannot separate prognosis from\n  predictive ICB benefit"),
    (8.75, "Multiplicity & Non-Overlap\n• Extensive exploratory testing\n• LM22 omits S100A8/A9 & CXCL8\n• Same-matrix purity & LOOCV\n  are not independent validation"),
]
for xc, txt in cols:
    ax.text(xc, 1.59, txt, ha="left", va="top", fontsize=7.0, color="#2D3748", linespacing=1.44)

fig.tight_layout(pad=0.3)
fig.savefig(fdir / "Figure1_Workflow.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ==============================================================================
# Figure 2: Clinical Transcriptomics (n=21), apeglm Volcano, Annotated Heatmap, BOR
# ==============================================================================
pca = pd.read_csv(tdir / "pca_n21_full.csv")
d15 = pd.read_csv(tdir / "deseq2_n21_1500.csv")
man = pd.read_csv(tdir / "manifest_internal.csv")
man21 = man[man["Primary_n21_Included"]].copy().sort_values(["Group_1500", "ebv_bound"], ascending=[False, True])
# Put Low_CP first then High_CP
man21 = pd.concat([
    man21[man21["Group_1500"] == "Low_CP"].sort_values("ebv_bound"),
    man21[man21["Group_1500"] == "High_CP"].sort_values("ebv_bound"),
], ignore_index=True)
rlog21 = pd.read_csv(tdir / "rlog_n21_blind.csv", index_col=0)
bor_sum = pd.read_csv(tdir / "clinical_endpoint_bor_summary.csv")

fig = plt.figure(figsize=(13.5, 9.6), dpi=300)
gs = GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.15], height_ratios=[1.0, 1.15], hspace=0.34, wspace=0.30)

# Panel A: PCA colored by continuous log10(EBV DNA)
axA = fig.add_subplot(gs[0, 0])
sc = axA.scatter(pca["PC1"], pca["PC2"], c=pca["log10_ebv_bound"], cmap="viridis_r", s=72, edgecolor="black", lw=0.6, zorder=3)
low_p = pca[pca["Group_1500"] == "Low_CP"]
axA.scatter(low_p["PC1"], low_p["PC2"], facecolors="none", edgecolors="#E64B35", s=135, lw=1.8, zorder=4, label="Low_CP (≤1,045; n=4)")
label_off = {"GSM7024402": (1.2, -0.5), "GSM7024416": (-1.5, 1.5), "GSM7024418": (-1.5, -2.5), "GSM7024411": (-1.5, -2.5)}
for _, r in low_p.iterrows():
    dx, dy = label_off.get(r["sample"], (0.8, 0.5))
    axA.text(r["PC1"] + dx, r["PC2"] + dy, r["sample"].replace("GSM7024", "G"),
             fontsize=6.5, color="#B91C1C", ha="left" if dx > 0 else "right")
cb = fig.colorbar(sc, ax=axA, pad=0.02, fraction=0.045)
cb.set_label("log10(EBV DNA copies/mL)", fontsize=7.5)
axA.set_xlim(pca["PC1"].min() - 6, pca["PC1"].max() + 7)
axA.set_ylim(pca["PC2"].min() - 4, pca["PC2"].max() + 5)
axA.set_xlabel("PC1 (26.9% variance)")
axA.set_ylabel("PC2 (14.6% variance)")
axA.set_title("A. Unsupervised 730-gene PCA (n = 21)")
axA.legend(loc="lower left", fontsize=7.0, frameon=True, facecolor="white")
axA.text(0.98, 0.03, "PC1 vs log10(EBV): ρ = +0.272, p = 0.233\nPERMANOVA ~1,500: R²=0.128, p=0.004\nbetadisper: 27.4 vs 20.3, p=0.013\n7,800 PERMANOVA: R²=0.046, p=0.505",
         transform=axA.transAxes, fontsize=6.1, va="bottom", ha="right", bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CBD5E0", alpha=0.94))

# Panel B: apeglm-shrunk Volcano (~1,500, n=21)
axB = fig.add_subplot(gs[0, 1])
vdf = d15.dropna(subset=["padj", "shrunk_lfc"]).copy()
vdf["neglogq"] = -np.log10(vdf["padj"].clip(lower=1e-12))
colors = np.where((vdf["padj"] < 0.01) & (vdf["shrunk_lfc"] > 2), "#D62728",
         np.where((vdf["padj"] < 0.01) & (vdf["shrunk_lfc"] < -2), "#1F77B4",
         np.where(vdf["padj"] < 0.05, "#94A3B8", "#CBD5E1")))
axB.scatter(vdf["shrunk_lfc"], vdf["neglogq"], c=colors, s=18, alpha=0.85, edgecolors="none")
axB.axvline(-2, color="#475569", ls="--", lw=0.8)
axB.axvline(2, color="#475569", ls="--", lw=0.8)
axB.axhline(-np.log10(0.01), color="#475569", ls="--", lw=0.8)
lbl_genes = ["CXCL8", "S100A8", "S100A9", "S100A12", "CSF3R", "SLC11A1", "TREM1", "IL1B", "IL6",
             "CCL21", "SPIB", "VCAM1", "FASLG", "MS4A1", "CCL19", "CXCL9", "CD3D", "CD247"]
offsets = {
    "CXCL8": (-0.25, 0.25), "S100A8": (-0.2, -0.45), "S100A9": (0.18, 0.2), "S100A12": (-0.15, -0.42),
    "CSF3R": (0.2, 0.25), "SLC11A1": (-0.1, 0.25), "TREM1": (-0.25, 0.18), "IL1B": (-0.2, -0.4),
    "IL6": (-0.25, -0.42), "CCL21": (-0.2, 0.35), "SPIB": (0.15, 0.28), "VCAM1": (0.2, 0.28),
    "FASLG": (0.22, 0.18), "MS4A1": (0.18, -0.42), "CCL19": (0.45, -0.25), "CXCL9": (-0.25, 0.35),
    "CD3D": (0.18, 0.55), "CD247": (0.42, 0.1),
}
for g in lbl_genes:
    sub = vdf[vdf["gene"] == g]
    if len(sub):
        rx, ry = sub["shrunk_lfc"].values[0], sub["neglogq"].values[0]
        dx, dy = offsets.get(g, (0.1, 0.1))
        axB.text(rx + dx, ry + dy, g, fontsize=6.1, fontweight="bold" if g in ["CXCL8","S100A8","S100A9","CSF3R","TREM1","CCL21","VCAM1"] else "normal",
                 color="#1E293B", ha="left" if dx >= 0 else "right")
axB.set_xlim(-5.9, 6.4)
axB.set_ylim(-0.3, 9.0)
axB.set_xlabel("apeglm-shrunk log2FC (High_CP / Low_CP)")
axB.set_ylabel("-log10(BH adjusted p)")
axB.set_title("B. apeglm-Shrunk Volcano (~1,500; n = 21: 4 vs 17)")
leg_h = [
    mpatches.Patch(color="#1F77B4", label="Lower in High_CP (64 shrunk strict; 76 raw)"),
    mpatches.Patch(color="#D62728", label="Higher in High_CP (9 shrunk strict; 12 raw)"),
    mpatches.Patch(color="#94A3B8", label="BH q < 0.05 only (78 genes)"),
]
axB.legend(handles=leg_h, loc="upper center", fontsize=6.2, frameon=True, facecolor="white")

# Panel C: Annotated Heatmap of Top 24 Headline Genes across n=21
axC = fig.add_subplot(gs[1, 0])
hm_genes = ["CCL21","SPIB","MS4A1","VCAM1","FASLG","CCL19","CXCL9","CD247","CD3D","PTEN","BCL2","GZMA","C7",
            "SLC11A1","S100A12","CSF3R","CXCL8","S100A8","S100A9","TREM1","IL1B","IL17A","CXCL2","IL6"]
s_order = man21["sample"].tolist()
mat = rlog21.loc[hm_genes, s_order].to_numpy()
zmat = (mat - mat.mean(axis=1, keepdims=True)) / (mat.std(axis=1, keepdims=True) + 1e-8)
im = axC.imshow(zmat, aspect="auto", cmap="RdBu_r", vmin=-2.3, vmax=2.3, interpolation="nearest")
axC.set_yticks(range(len(hm_genes)))
axC.set_yticklabels(hm_genes, fontsize=6.3)
axC.set_xticks(range(len(s_order)))
axC.set_xticklabels([f"{'L' if i<4 else 'H'}{i+1 if i<4 else i-3}" for i in range(len(s_order))], fontsize=6.1, rotation=90)
axC.axvline(3.5, color="black", lw=1.4)
# Annotation bar above heatmap for 7,800 group, Stage4C, and BOR
for i, (_, r) in enumerate(man21.iterrows()):
    # 7,800 bar
    c78 = "#60A5FA" if r["Group_7800"] == "EBV_low_7800" else "#F87171"
    axC.add_patch(mpatches.Rectangle((i-0.5, -1.35), 1.0, 0.45, color=c78, clip_on=False))
    # Stage4C bar
    cst = "#1E293B" if r["stage"] == "4C" else "#CBD5E1"
    axC.add_patch(mpatches.Rectangle((i-0.5, -1.90), 1.0, 0.45, color=cst, clip_on=False))
    # BOR bar
    cbor = "#10B981" if r["BOR"] == "PR" else ("#FBBF24" if r["BOR"] == "SD" else "#9CA3AF")
    axC.add_patch(mpatches.Rectangle((i-0.5, -2.45), 1.0, 0.45, color=cbor, clip_on=False))
axC.text(-0.7, -1.12, "7,800", fontsize=5.8, ha="right", va="center", clip_on=False)
axC.text(-0.7, -1.68, "IVC", fontsize=5.8, ha="right", va="center", clip_on=False)
axC.text(-0.7, -2.23, "BOR", fontsize=5.8, ha="right", va="center", clip_on=False)
axC.set_title("C. Headline 24 Genes (n = 21 blind rlog z-score)", pad=28)
cbar_c = fig.colorbar(im, ax=axC, fraction=0.035, pad=0.02)
cbar_c.set_label("Row z-score", fontsize=7.0)

# Panel D: Clinical Best Overall Response (BOR) by 7,800 & ~1,500 + Lim et al. reference
axD = fig.add_subplot(gs[1, 1])
labels = ["Lim 2023\n(26 pt)\n<7,800 IU", "Lim 2023\n(26 pt)\n≥7,800 IU",
          "n=21\n<7,800 cp\n(n=9)", "n=21\n≥7,800 cp\n(n=12)",
          "n=21\n≤1,045 cp\n(n=4)", "n=21\n≥1,995 cp\n(n=17)"]
pr_pcts = [8/14*100, 2/12*100, 5/9*100, 3/12*100, 2/4*100, 6/17*100]
sd_pcts = [0, 0, 1/9*100, 5/12*100, 0/4*100, 6/17*100]
pd_pcts = [0, 0, 3/9*100, 4/12*100, 2/4*100, 5/17*100]
x = np.arange(len(labels))
w = 0.62
axD.bar(x[:2], pr_pcts[:2], width=w, color="#059669", label="PR (Lim 2023: PR only shown)")
axD.bar(x[2:], pr_pcts[2:], width=w, color="#10B981", label="PR")
axD.bar(x[2:], sd_pcts[2:], width=w, bottom=pr_pcts[2:], color="#FBBF24", label="SD")
axD.bar(x[2:], pd_pcts[2:], width=w, bottom=np.array(pr_pcts[2:])+np.array(sd_pcts[2:]), color="#94A3B8", label="PD")
pr_txt = ["8/14\n57%", "2/12\n17%", "5/9\n56%", "3/12\n25%", "2/4\n50%", "6/17\n35%"]
for xi, pv, pt in zip(x, pr_pcts, pr_txt):
    axD.text(xi, pv/2 if pv > 14 else pv + 6, pt, ha="center", va="center", fontsize=6.8, fontweight="bold", color="white" if pv > 14 else "#1E293B")
axD.axvline(1.5, color="#64748B", ls=":", lw=1.0)
axD.axvline(3.5, color="#64748B", ls=":", lw=1.0)
axD.text(0.5, 104, "Fisher p = 0.051\nPFS 6.8 vs 2.8 mo", ha="center", fontsize=6.7, color="#334155")
axD.text(2.5, 104, "Fisher p = 0.203\nOR 3.50 (0.43–35.6)", ha="center", fontsize=6.7, color="#334155")
axD.text(4.5, 104, "Fisher p = 0.618\nOR 1.78 (0.10–30.7)", ha="center", fontsize=6.7, color="#334155")
axD.set_xticks(x)
axD.set_xticklabels(labels, fontsize=7.0)
axD.set_ylim(0, 136)
axD.set_ylabel("Proportion of patients (%)")
axD.set_title("D. Best Overall Response (BOR) by EBV DNA Stratification")
axD.legend(loc="upper center", bbox_to_anchor=(0.5, 0.99), fontsize=6.4, ncol=4, frameon=True, facecolor="white")

fig.savefig(fdir / "Figure2_Clinical_Transcriptomics_and_BOR.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ==============================================================================
# Figure 3: Robustness Across Models, Drop-One Low_CP + Floor, Continuous EBV
# ==============================================================================
hg14 = ["CXCL8","S100A8","S100A9","S100A12","CSF3R","SLC11A1","TREM1","IL1B","IL6","CCL21","SPIB","VCAM1","CD3D","CD247"]
models_meta = [
    ("deseq2_n21_1500.csv", "log2FoldChange", "~1,500 raw (n=21)", "#1D4ED8", "o"),
    ("deseq2_n21_1500.csv", "shrunk_lfc", "~1,500 apeglm", "#3B82F6", "s"),
    ("deseq2_n21_7800.csv", "log2FoldChange", "7,800 copies/mL (9v12)", "#DC2626", "^"),
    ("deseq2_n21_age_adj_1500.csv", "log2FoldChange", "Age-adj (n=21)", "#0891B2", "D"),
    ("deseq2_n21_batch_adj_1500.csv", "log2FoldChange", "Batch-adj (n=21)", "#7C3AED", "v"),
    ("deseq2_n21_purity_adj_1500.csv", "log2FoldChange", "Purity-adj (n=21)", "#059669", "P"),
    ("deseq2_n21_stage4c_adj_1500.csv", "log2FoldChange", "Stage4C-adj (n=21)", "#D97706", "X"),
    ("deseq2_stage4a_4b_n8.csv", "log2FoldChange", "IVA–IVB restricted (4v4)", "#111827", "*"),
]

fig = plt.figure(figsize=(14.0, 9.2), dpi=300)
gs = GridSpec(2, 2, figure=fig, width_ratios=[1.2, 1.0], height_ratios=[1.20, 1.0], hspace=0.62, wspace=0.28)

axA = fig.add_subplot(gs[0, :])
y_pos = np.arange(len(hg14))
offsets_y = np.linspace(-0.28, 0.28, len(models_meta))
loaded_m = {}
for (fn, col, lbl, clr, mk), oy in zip(models_meta, offsets_y):
    if fn not in loaded_m:
        loaded_m[fn] = pd.read_csv(tdir / fn).set_index("gene")
    vals = [loaded_m[fn].loc[g, col] for g in hg14]
    axA.scatter(vals, y_pos + oy, color=clr, marker=mk, s=42 if mk != "*" else 68, label=lbl, alpha=0.92, zorder=3)
axA.axvline(0, color="#334155", lw=1.0, ls="-")
axA.axvline(-2, color="#94A3B8", lw=0.7, ls="--")
axA.axvline(2, color="#94A3B8", lw=0.7, ls="--")
axA.set_yticks(y_pos)
axA.set_yticklabels(hg14, fontsize=8.0)
axA.invert_yaxis()
axA.set_xlabel("log2 fold change (Higher EBV group vs. Lower EBV group)")
axA.set_title("A. Effect-Size Consistency Across Threshold, Shrinkage, Age, Batch, Purity, and Stage-Restricted Models")
axA.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=4, fontsize=7.2, frameon=True, facecolor="white")

# Panel B: Drop-one Low_CP heatmap (log2FC) + floor summary
axB = fig.add_subplot(gs[1, 0])
dr = pd.read_csv(tdir / "drop_one_lowcp_influence.csv")
low_samples = sorted(dr["Dropped_Sample"].unique())
hm_dr_genes = ["CXCL8","S100A8","S100A9","S100A12","CSF3R","SLC11A1","TREM1","IL1B","IL6","CCL21","SPIB","VCAM1"]
mat_dr = np.zeros((len(hm_dr_genes), len(low_samples) + 1))
d15_i = loaded_m["deseq2_n21_1500.csv"]
for i, g in enumerate(hm_dr_genes):
    mat_dr[i, 0] = d15_i.loc[g, "log2FoldChange"]
    for j, sid in enumerate(low_samples):
        row = dr[(dr["gene"] == g) & (dr["Dropped_Sample"] == sid)]
        mat_dr[i, j + 1] = row["log2FoldChange"].values[0]
im_dr = axB.imshow(mat_dr, cmap="RdBu_r", vmin=-6.5, vmax=6.5, aspect="auto")
for i in range(len(hm_dr_genes)):
    for j in range(len(low_samples) + 1):
        val = mat_dr[i, j]
        star = ""
        if j > 0:
            qv = dr[(dr["gene"] == hm_dr_genes[i]) & (dr["Dropped_Sample"] == low_samples[j-1])]["padj"].values[0]
            star = "*" if pd.notna(qv) and qv < 0.01 else ("†" if pd.notna(qv) and qv < 0.05 else "")
        axB.text(j, i, f"{val:+.1f}{star}", ha="center", va="center", fontsize=6.4,
                 color="white" if abs(val) > 3.6 else "#111827")
axB.set_yticks(range(len(hm_dr_genes)))
axB.set_yticklabels(hm_dr_genes, fontsize=7.5)
x_lbls = ["Full\nn=21"] + [f"−{s[-4:]}\n({dr[dr['Dropped_Sample']==s]['Dropped_EBV'].values[0]})" for s in low_samples]
axB.set_xticks(range(len(x_lbls)))
axB.set_xticklabels(x_lbls, fontsize=6.7)
axB.set_title("B. Drop-One Low_CP Influence (*q<0.01, †q<0.05)\nCount floors ≥2/3/4/5: 88 / 81 / 80 / 80 strict DEGs", fontsize=8.8)

# Panel C: Continuous log10(EBV DNA) 2x2 mini-scatter inside gs[1,1]
gs_c = gs[1, 1].subgridspec(2, 2, hspace=0.45, wspace=0.35)
cont_all = pd.read_csv(tdir / "continuous_ebv_all730.csv").set_index("Gene")
for idx, g in enumerate(["IL6", "CXCL8", "S100A8", "VCAM1"]):
    ax_m = fig.add_subplot(gs_c[idx // 2, idx % 2])
    y_expr = rlog21.loc[g, man21["sample"]].to_numpy()
    x_ebv = man21["log10_ebv_bound"].to_numpy()
    cens = man21["ebv_censored"].to_numpy()
    grp = man21["Group_1500"].to_numpy()
    for mask, mk, clr in [
        ((grp == "Low_CP") & (cens == "exact"), "o", "#2563EB"),
        ((grp == "Low_CP") & (cens != "exact"), "<", "#2563EB"),
        ((grp == "High_CP") & (cens == "exact"), "o", "#DC2626"),
        ((grp == "High_CP") & (cens != "exact"), ">", "#DC2626"),
    ]:
        ax_m.scatter(x_ebv[mask], y_expr[mask], marker=mk, color=clr, s=30, alpha=0.88, edgecolor="white", lw=0.4)
    ax_m.axvline(np.log10(1500), color="#64748B", ls="--", lw=0.7)
    ax_m.axvline(np.log10(7800), color="#991B1B", ls=":", lw=0.7)
    rho = cont_all.loc[g, "Spearman_rho_n21"]
    pv = cont_all.loc[g, "Spearman_p_n21"]
    ax_m.set_title(f"{g} (ρ={rho:+.2f}, p={pv:.3f})", fontsize=8.0, fontweight="bold")
    if idx >= 2:
        ax_m.set_xlabel("log10(EBV DNA)", fontsize=7.0)
    if idx % 2 == 0:
        ax_m.set_ylabel("blind rlog", fontsize=7.0)
    ax_m.tick_params(labelsize=6.5)

fig.suptitle("C. Continuous log10(EBV DNA) Associations (0/730 panel BH q<0.05; triangles = censored)", x=0.74, y=0.428, fontsize=7.4, color="#334155")
fig.savefig(fdir / "Figure3_Robustness_Collinearity_Purity_Batch.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ==============================================================================
# Figure 6: LM22 Per-Cell-Type Coverage, Multi-Method Deconv, ESTIMATE Purity, Gene-LM22
# ==============================================================================
cov_df = pd.read_csv(tdir / "SuppTable_LM22_PerCellType_Coverage.csv").sort_values("Top1_Coverage_Pct")
dec_df = pd.read_csv(tdir / "SuppTable_MultiMethod_Deconv_n21.csv")
gc_df = pd.read_csv(tdir / "gene_lm22_spearman_n21_m528.csv")

fig = plt.figure(figsize=(13.8, 9.6), dpi=300)
gs = GridSpec(2, 2, figure=fig, width_ratios=[1.05, 1.15], height_ratios=[1.05, 1.1], hspace=0.38, wspace=0.34)

# Panel A: Per-cell-type LM22 top-1 coverage
axA = fig.add_subplot(gs[0, 0])
bar_cols = ["#DC2626" if ct in ["Neutrophils", "Mast cells activated"] else "#64748B" for ct in cov_df["Cell_Type"]]
axA.barh(cov_df["Cell_Type"], cov_df["Top1_Coverage_Pct"], color=bar_cols, alpha=0.88)
for i, (_, r) in enumerate(cov_df.iterrows()):
    axA.text(r["Top1_Coverage_Pct"] + 0.8, i, f"{r['Top1_In_IO360_750']}/{r['Top1_LM22_Genes']} ({r['Top1_Coverage_Pct']:.0f}%)",
             va="center", fontsize=5.8, color="#1E293B")
axA.set_xlim(0, 68)
axA.tick_params(axis="y", labelsize=6.5)
axA.set_xlabel("IO360 coverage of LM22 top-1 marker genes (%)")
axA.set_title("A. Per-Cell-Type LM22 Coverage (Red = q<0.05 in CIBERSORT)")
axA.text(0.98, 0.04, "Absent from LM22:\nS100A8, S100A9, CXCL8,\nSLC11A1, CXCL2, CCL21, VCAM1",
         transform=axA.transAxes, ha="right", va="bottom", fontsize=6.1,
         bbox=dict(boxstyle="round,pad=0.3", fc="#FEF2F2", ec="#FCA5A5"))

# Panel B: Multi-method signed -log10(p) summary (~1,500 vs 7,800)
axB = fig.add_subplot(gs[0, 1])
sel_rows = dec_df[(dec_df["Stratification"] == "Group_1500") & (dec_df["Wilcoxon_p"].notna())].copy()
sel_rows["signed_p"] = -np.log10(sel_rows["Wilcoxon_p"].clip(lower=1e-6)) * np.sign(sel_rows["High_minus_Low"])
sel_rows["label"] = sel_rows["Method"] + ": " + sel_rows["Cell_or_Score"]
top_sel = pd.concat([
    sel_rows[sel_rows["signed_p"] < 0].nsmallest(7, "signed_p"),
    sel_rows[sel_rows["signed_p"] > 0].nlargest(7, "signed_p"),
]).drop_duplicates("label").sort_values("signed_p")
cols_b = ["#1F77B4" if v < 0 else "#D62728" for v in top_sel["signed_p"]]
axB.barh(top_sel["label"], top_sel["signed_p"], color=cols_b, alpha=0.85)
for i, (_, r) in enumerate(top_sel.iterrows()):
    q_tag = "*" if pd.notna(r["BH_q"]) and r["BH_q"] < 0.05 else ""
    xp = r["signed_p"]
    axB.text(xp + (0.07 if xp >= 0 else -0.07), i, f"p={r['Wilcoxon_p']:.3f}{q_tag}",
             va="center", ha="left" if xp >= 0 else "right", fontsize=6.0)
axB.axvline(0, color="#334155", lw=0.8)
axB.axvline(-np.log10(0.05), color="#94A3B8", ls="--", lw=0.7)
axB.axvline(np.log10(0.05), color="#94A3B8", ls="--", lw=0.7)
axB.set_xlim(-3.9, 2.8)
axB.tick_params(axis="y", labelsize=6.5)
axB.set_xlabel("Signed -log10(Wilcoxon p)  [Blue: higher in Low_CP | Red: higher in High_CP]")
axB.set_title("B. Multi-Method Deconvolution (~1,500; n=21; *per-method BH q<0.05)")

# Panel C: ESTIMATE Tumor Purity per sample (~1,500 & 7,800)
axC = fig.add_subplot(gs[1, 0])
pur_groups = [
    ("≤1,045\n(n=4)", man21[man21["Group_1500"]=="Low_CP"]["ESTIMATE_Purity"].to_numpy(), "#2563EB"),
    ("≥1,995\n(n=17)", man21[man21["Group_1500"]=="High_CP"]["ESTIMATE_Purity"].to_numpy(), "#DC2626"),
    ("<7,800\n(n=9)", man21[man21["Group_7800"]=="EBV_low_7800"]["ESTIMATE_Purity"].to_numpy(), "#0284C7"),
    ("≥7,800\n(n=12)", man21[man21["Group_7800"]=="EBV_high_7800"]["ESTIMATE_Purity"].to_numpy(), "#EA580C"),
]
rng = np.random.default_rng(7)
for i, (gl, vals, clr) in enumerate(pur_groups):
    axC.boxplot(vals, positions=[i], widths=0.45, patch_artist=True,
                boxprops=dict(facecolor=clr, alpha=0.25, edgecolor=clr),
                medianprops=dict(color=clr, lw=1.6), showfliers=False)
    axC.scatter(i + rng.uniform(-0.12, 0.12, size=len(vals)), vals, color=clr, s=28, alpha=0.9, edgecolor="white", lw=0.4)
axC.axvline(1.5, color="#94A3B8", ls=":", lw=1.0)
axC.text(0.5, 0.829, "Wilcoxon p = 0.362\n(0.813 vs 0.810)", ha="center", fontsize=6.8)
axC.text(2.5, 0.829, "Wilcoxon p = 0.310\n(0.809 vs 0.811)", ha="center", fontsize=6.8)
axC.set_xticks(range(4))
axC.set_xticklabels([g[0] for g in pur_groups], fontsize=7.6)
axC.set_ylim(0.798, 0.834)
axC.set_ylabel("ESTIMATE tumor purity score")
axC.set_title("C. ESTIMATE Tumor Purity (Same-Matrix Sensitivity, n = 21)")

# Panel D: Gene-LM22 Spearman correlation heatmap (14 headline genes x top 10 LM22 cells; m = 528)
axD = fig.add_subplot(gs[1, 1])
top_cells = ["Neutrophils", "Mast cells activated", "Eosinophils", "Macrophages M1", "Macrophages M0",
             "T cells CD8", "T cells gamma delta", "B cells memory", "Plasma cells", "Monocytes"]
piv_r = gc_df.pivot(index="Gene", columns="LM22_Cell", values="rho").loc[hg14, top_cells]
piv_q = gc_df.pivot(index="Gene", columns="LM22_Cell", values="BH_q_528").loc[hg14, top_cells]
im_d = axD.imshow(piv_r.to_numpy(), cmap="RdBu_r", vmin=-0.9, vmax=0.9, aspect="auto")
for i in range(len(hg14)):
    for j in range(len(top_cells)):
        qv = piv_q.iloc[i, j]
        if pd.notna(qv) and qv < 0.05:
            axD.text(j, i, "**" if qv < 0.01 else "*", ha="center", va="center", fontsize=8.0, color="white" if abs(piv_r.iloc[i,j]) > 0.55 else "black")
axD.set_yticks(range(len(hg14)))
axD.set_yticklabels(hg14, fontsize=6.8)
axD.set_xticks(range(len(top_cells)))
axD.set_xticklabels(top_cells, fontsize=6.2, rotation=40, ha="right")
axD.set_title("D. Gene–LM22 Spearman Matrix (m = 528 tests; 12 pairs q<0.05)")
cb_d = fig.colorbar(im_d, ax=axD, fraction=0.04, pad=0.02)
cb_d.set_label("Spearman ρ", fontsize=7.0)

fig.savefig(fdir / "Figure6_Deconvolution_LM22Coverage_and_Purity.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ==============================================================================
# Supp Fig S5: Relocated Non-Validated Internal LOOCV, NB Collapse & Perm Nulls
# ==============================================================================
ml15 = pd.read_csv(tdir / "ml_performance_n21.csv").set_index("Model")
ml78 = pd.read_csv(tdir / "ml_performance_n21_7800.csv").set_index("Model")
nb_ps = pd.read_csv(tdir / "ml_naive_bayes_persample_n21.csv")
perm_sum = pd.read_csv(tdir / "ml_permutation_n21.csv").set_index("Model")
perm_draws = pd.read_csv(tdir / "ml_permutation_null_draws_n21.csv")

fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6), dpi=300,
                         gridspec_kw={"width_ratios": [1.18, 1.0], "height_ratios": [1.0, 1.0], "hspace": 0.36, "wspace": 0.28})
ax1, ax2 = axes[0, 0], axes[0, 1]
ax3, ax4 = axes[1, 0], axes[1, 1]

models_ord = ["LASSO", "Elastic Net", "Linear SVM", "Ridge", "Extra Trees", "Random Forest", "Naive Bayes"]
y_m = np.arange(len(models_ord))
bh = 0.36
ax1.barh(y_m - bh/2, [ml15.loc[m, "Balanced_Accuracy"] for m in models_ord], height=bh, color="#2563EB", label="~1,500 (4v17; post hoc contrast)")
ax1.barh(y_m + bh/2, [ml78.loc[m, "Balanced_Accuracy"] for m in models_ord], height=bh, color="#94A3B8", label="7,800 copies/mL (9v12; num. sens.)")
ax1.axvline(0.5, color="#DC2626", ls="--", lw=1.0, label="Chance level (0.50)")
for i, m in enumerate(models_ord):
    v15 = ml15.loc[m, "Balanced_Accuracy"]
    v78 = ml78.loc[m, "Balanced_Accuracy"]
    ax1.text(v15 + 0.015, i - bh/2, f"{v15:.2f}", va="center", fontsize=6.8)
    ax1.text(v78 + 0.015, i + bh/2, f"{v78:.2f}", va="center", fontsize=6.8)
ax1.set_yticks(y_m)
ax1.set_yticklabels(models_ord, fontsize=8.0)
ax1.invert_yaxis()
ax1.set_xlim(0, 1.06)
ax1.set_xlabel("Held-out LOOCV Balanced Accuracy (n = 21)")
ax1.set_title("A. Internal LOOCV Restatement (~1,500 vs 7,800)")
ax1.legend(loc="lower right", fontsize=6.7, frameon=True, facecolor="white")

# Panel B: Naive Bayes posterior probability collapse
rng2 = np.random.default_rng(11)
y_nb = nb_ps["y_true_High1"].to_numpy()
p_nb = nb_ps["NB_prob_High1"].to_numpy()
for cls, lbl, clr in [(0, "True Low_CP (n=4)", "#2563EB"), (1, "True High_CP (n=17)", "#DC2626")]:
    m_c = y_nb == cls
    ax2.scatter(cls + rng2.uniform(-0.14, 0.14, m_c.sum()), p_nb[m_c], color=clr, s=55, alpha=0.85, edgecolor="black", lw=0.4, label=lbl)
ax2.axhline(0.5, color="#475569", ls="--", lw=0.9)
ax2.set_xticks([0, 1])
ax2.set_xticklabels(["Low_CP\n(y = 0)", "High_CP\n(y = 1)"], fontsize=8.5)
ax2.set_ylabel("Naive Bayes P(High_CP | LM22)")
ax2.set_ylim(-0.08, 1.08)
ax2.set_title("B. Naive Bayes Probability Collapse (BA = AUC = 0.412)")
ax2.text(0.5, 0.57, "3 LM22 features have var = 0 in Low_CP:\nall 21/21 posteriors collapse to ~0 or ~1;\n4/4 Low_CP misclassified as High_CP (prob=1.0)",
         ha="center", va="bottom", transform=ax2.transAxes, fontsize=6.5,
         bbox=dict(boxstyle="round,pad=0.3", fc="#FEF2F2", ec="#FCA5A5"))
ax2.legend(loc="lower left", bbox_to_anchor=(0.02, 0.14), fontsize=7.0, frameon=True, facecolor="white")

# Panel C: 1,000-iteration label-permutation null distributions for AUC (~1,500, n = 21)
auc_bins = np.linspace(0.0, 1.02, 26)
for mname, fc, ec, ls_obs in [
    ("LASSO", "#2563EB", "#1D4ED8", "-"),
    ("Elastic Net", "#F59E0B", "#B45309", "--"),
]:
    vals = perm_draws.loc[perm_draws["Model"] == mname, "Perm_AUC"].to_numpy()
    obs_v = float(perm_sum.loc[mname, "Observed_AUC"])
    p_v = float(perm_sum.loc[mname, "Perm_p_AUC"])
    ax3.hist(vals, bins=auc_bins, density=False, color=fc, alpha=0.34, edgecolor="none", label=f"{mname} null (n=1,000)")
    ax3.hist(vals, bins=auc_bins, density=False, histtype="step", color=ec, lw=1.3)
    ax3.axvline(obs_v, color=ec, ls=ls_obs, lw=1.9, label=f"{mname} obs = {obs_v:.3f} (p = {p_v:.3f})")

ax3.set_xlim(0.0, 1.04)
ax3.set_ylim(0, 114)
ax3.set_xlabel("Permuted / Observed LOOCV AUC (n = 21, ~1,500)")
ax3.set_ylabel("Permutation count")
ax3.set_title("C. Label-Permutation Null Distribution: AUC (1,000 runs)")
txt_c = (
    f"LASSO: mean {perm_sum.loc['LASSO', 'Null_AUC_mean']:.3f}, "
    f"95th {perm_sum.loc['LASSO', 'Null_AUC_95th']:.3f}, p = {perm_sum.loc['LASSO', 'Perm_p_AUC']:.3f}\n"
    f"Elastic Net: mean {perm_sum.loc['Elastic Net', 'Null_AUC_mean']:.3f}, "
    f"95th {perm_sum.loc['Elastic Net', 'Null_AUC_95th']:.3f}, p = {perm_sum.loc['Elastic Net', 'Perm_p_AUC']:.3f}"
)
ax3.text(0.02, 0.96, txt_c, transform=ax3.transAxes, ha="left", va="top", fontsize=6.2,
         bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CBD5E0", alpha=0.95))
ax3.legend(loc="upper right", fontsize=6.1, frameon=True, facecolor="white", edgecolor="#CBD5E0")

# Panel D: 1,000-iteration label-permutation null distributions for Balanced Accuracy (~1,500, n = 21)
ba_bins = np.linspace(0.15, 1.02, 24)
for mname, fc, ec, ls_obs in [
    ("LASSO", "#2563EB", "#1D4ED8", "-"),
    ("Elastic Net", "#F59E0B", "#B45309", "--"),
]:
    vals = perm_draws.loc[perm_draws["Model"] == mname, "Perm_BA"].to_numpy()
    obs_v = float(perm_sum.loc[mname, "Observed_BA"])
    p_v = float(perm_sum.loc[mname, "Perm_p_BA"])
    ax4.hist(vals, bins=ba_bins, density=False, color=fc, alpha=0.34, edgecolor="none", label=f"{mname} null (n=1,000)")
    ax4.hist(vals, bins=ba_bins, density=False, histtype="step", color=ec, lw=1.3)
    ax4.axvline(obs_v, color=ec, ls=ls_obs, lw=1.9, label=f"{mname} obs = {obs_v:.3f} (p = {p_v:.3f})")

ax4.set_xlim(0.15, 1.04)
ax4.set_ylim(0, 148)
ax4.set_xlabel("Permuted / Observed LOOCV Balanced Accuracy (n = 21, ~1,500)")
ax4.set_ylabel("Permutation count")
ax4.set_title("D. Label-Permutation Null Distribution: Balanced Accuracy")
txt_d = (
    f"LASSO: mean {perm_sum.loc['LASSO', 'Null_BA_mean']:.3f}, "
    f"95th {perm_sum.loc['LASSO', 'Null_BA_95th']:.3f}, p = {perm_sum.loc['LASSO', 'Perm_p_BA']:.3f}\n"
    f"Elastic Net: mean {perm_sum.loc['Elastic Net', 'Null_BA_mean']:.3f}, "
    f"95th {perm_sum.loc['Elastic Net', 'Null_BA_95th']:.3f}, p = {perm_sum.loc['Elastic Net', 'Perm_p_BA']:.3f}"
)
ax4.text(0.02, 0.96, txt_d, transform=ax4.transAxes, ha="left", va="top", fontsize=6.2,
         bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CBD5E0", alpha=0.95))
ax4.legend(loc="upper right", fontsize=6.1, frameon=True, facecolor="white", edgecolor="#CBD5E0")

fig.subplots_adjust(left=0.09, right=0.98, top=0.94, bottom=0.07, hspace=0.36, wspace=0.28)
fig.savefig(fdir / "SuppFig_S5_LOOCV_and_NB_Audit.png", dpi=300, bbox_inches="tight")
plt.close(fig)

dynamic_count = 5
print(f"Dynamic figures generated: {dynamic_count} (Figure1, Figure2, Figure3, Figure6, SuppFig_S5)")
print(f"Optional static panels copied: {len(copied_static)}/{len(static_panels)}")
if skipped_static:
    print(f"Optional static panels skipped ({len(skipped_static)}): {', '.join(skipped_static)}")
