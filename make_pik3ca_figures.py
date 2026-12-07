"""Generate 300-DPI publication Figures 1-3 for the PIK3CA Verified AI Target-Triage preprint."""

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.6,
    "axes.titlesize": 10.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.facecolor": "white",
})

# =====================================================================
# FIGURE 1: Broad DepMap Breast PIK3CA Co-Dependencies + 3-Cohort GEO Audit
# =====================================================================
with open(BASE_DIR / "depmap_pik3ca_codependencies.csv") as f:
    dep_map = {r["gene"]: r for r in csv.DictReader(f)}

with open(BASE_DIR / "geo_pik3ca_audit_results.csv") as f:
    geo_map = {(r["cohort"], r["contrast"], r["gene"]): r for r in csv.DictReader(f)}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.4), gridspec_kw={"width_ratios": [1.02, 1.42]})

# Panel A: 14 key genes in N = 29 breast PIK3CA-dependent lines
dep_order = [
    "MYC", "MTOR", "RPTOR", "CCND1", "CDK4", "MCL1", "FOXA1",
    "ERBB2", "GATA3", "AKT1", "ERBB3", "ESR1", "CDK6", "BCL2",
]
dep_pcts = [float(dep_map[g]["breast_pik3ca_dep_pct"]) for g in dep_order]
dep_meds = [float(dep_map[g]["breast_pik3ca_dep_median"]) for g in dep_order]
dep_rs   = [float(dep_map[g]["pearson_r_with_PIK3CA_breast"]) for g in dep_order]
cols_a   = [
    "#1d4ed8" if p >= 85 else ("#0f766e" if p >= 55 else ("#d97706" if p >= 25 else "#94a3b8"))
    for p in dep_pcts
]

y = np.arange(len(dep_order))[::-1]
ax1.barh(y, dep_pcts, color=cols_a, height=0.68)
ax1.set_yticks(y)
ylabels_a = [f"{g}*" if r >= 0.35 else g for g, r in zip(dep_order, dep_rs)]
ax1.set_yticklabels(ylabels_a, fontweight="bold", fontsize=8.1)
ax1.set_xlim(0, 165)
ax1.set_xlabel("% Dependent in Breast PIK3CA-Addicted Lines (geneEffect < -0.5)")
ax1.set_title("A. Broad DepMap Breast PIK3CA-Dep (N = 29/53; *r ≥ 0.35)")
for yi, pct, med, r in zip(y, dep_pcts, dep_meds, dep_rs):
    r_txt = f" r={r:+.2f}" if r >= 0.30 else ""
    ax1.text(pct + 2.2, yi, f"{pct:.1f}% ({med:+.2f}){r_txt}", va="center", fontsize=7.0, color="#1e293b")

# Panel B: 3-Cohort Human Breast Cancer RNA-seq Empirical Log2FC Heatmap (90 analyzed samples)
hm_genes = [
    "ERBB3", "FOXO1", "FOXO3", "INSR", "IGF1R", "PIK3IP1", "TXNIP", "PTEN",
    "PIK3CA", "AKT1", "ESR1", "PGR", "GREB1",
    "CCND1", "MKI67", "SCD", "ACLY", "MCL1",
]
hm_specs = [
    ("GSE255765_MCF7",   "Inavolisib_vs_DMSO",              "MCF-7\nInavo\n(n=8)"),
    ("GSE255765_MCF7",   "Giredestrant+Inavolisib_vs_DMSO", "MCF-7\nGir+Ina\n(n=8)"),
    ("GSE255765_MCF7",   "Triplet_Palbo+Gir+Inavo_vs_DMSO", "MCF-7\nTriplet\n(n=8)"),
    ("GSE345875_SUM159", "Inavolisib_vs_DMSO",              "SUM159\nInavo\n(n=4)"),
    ("GSE345875_SUM159", "Inavolisib+ZEN3694_vs_DMSO",      "SUM159\nIna+BETi\n(n=4)"),
    ("GSE207514_T47D",   "BYL719_Pooled_vs_DMSO",           "T47D\nBYL719\n(n=6)"),
]
hm_data = np.zeros((len(hm_genes), len(hm_specs)))
hm_q = np.ones((len(hm_genes), len(hm_specs)))
for i, g in enumerate(hm_genes):
    for j, (coh, con, _) in enumerate(hm_specs):
        rec = geo_map[(coh, con, g)]
        hm_data[i, j] = float(rec["log2fc"])
        hm_q[i, j] = float(rec["q_value"])

im = ax2.imshow(hm_data, cmap="RdBu_r", vmin=-2.2, vmax=2.2, aspect="auto")
ax2.set_xticks(range(len(hm_specs)))
ax2.set_xticklabels([x[2] for x in hm_specs], fontsize=7.6, fontweight="bold")
ax2.set_yticks(range(len(hm_genes)))
ax2.set_yticklabels(hm_genes, fontweight="bold", fontsize=7.9)
ax2.set_title("B. Human Breast Cancer PI3Kα Audit (90 Analyzed Profiles, 3 GEO Cohorts)")

for i in range(hm_data.shape[0]):
    for j in range(hm_data.shape[1]):
        v = hm_data[i, j]
        q = hm_q[i, j]
        star = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ""))
        tc = "white" if abs(v) > 1.25 else "#0f172a"
        ax2.text(
            j, i, f"{v:+.2f}{star}", ha="center", va="center",
            fontsize=6.5, color=tc, fontweight="bold" if (star or abs(v) >= 0.5) else "normal",
        )

ax2.axvline(2.5, color="#0f172a", lw=1.3, ls="--")
ax2.axvline(4.5, color="#0f172a", lw=1.3, ls="--")
ax2.axhline(7.5, color="#0f172a", lw=1.0, ls=":")
ax2.axhline(9.5, color="#0f172a", lw=1.0, ls=":")
ax2.axhline(12.5, color="#0f172a", lw=1.0, ls=":")
cbar = fig.colorbar(im, ax=ax2, fraction=0.036, pad=0.02)
cbar.set_label("Log2 Fold-Change vs. DMSO (* q<0.05, ** q<0.01, *** q<0.001)", fontsize=7.5)

plt.tight_layout()
fig1_p = FIG_DIR / "Figure1_PIK3CA_DepMap_and_GEO_Audit.png"
plt.savefig(fig1_p)
plt.close()

# =====================================================================
# FIGURE 2: Breast-Cancer-Stratified FAERS Forest Plot + Real-World DDIs
# =====================================================================
with open(BASE_DIR / "faers_pik3ca_results.csv") as f:
    faers_rows = list(csv.DictReader(f))

bc_lu = {
    (r["drug"], r["ae"]): r
    for r in faers_rows
    if r["section"] == "disproportionality" and r["cohort"] == "BreastCancer_Only"
}
ddi_lu = {
    (r["drug"], r["comparator"], r["ae"]): r
    for r in faers_rows
    if r["section"] == "ddi_fisher"
}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.6), gridspec_kw={"width_ratios": [1.18, 1.06]})

# Panel A: Strictly Breast-Cancer-Stratified FAERS (N = 325,567)
forest_specs = [
    ("Inavolisib — Hyperglycemia (45.9%)", "inavolisib",   "Hyperglycemia",         "#dc2626"),
    ("Alpelisib — Hyperglycemia (38.4%)",  "alpelisib",    "Hyperglycemia",         "#ea580c"),
    ("Capivasertib — Hyperglycemia (22.8%)","capivasertib","Hyperglycemia",         "#d97706"),
    ("Everolimus — Hyperglycemia (5.3%)",  "everolimus",   "Hyperglycemia",         "#64748b"),
    ("Palbociclib — Hyperglycemia (1.6%)", "palbociclib",  "Hyperglycemia",         "#2563eb"),
    ("Inavolisib — DKA (6.4%)",            "inavolisib",   "Diabetic_Ketoacidosis", "#dc2626"),
    ("Capivasertib — DKA (4.8%, 31% fat)", "capivasertib", "Diabetic_Ketoacidosis", "#b91c1c"),
    ("Alpelisib — DKA (3.4%)",             "alpelisib",    "Diabetic_Ketoacidosis", "#ea580c"),
    ("Everolimus — DKA (0.15%)",           "everolimus",   "Diabetic_Ketoacidosis", "#64748b"),
    ("Capivasertib — SCAR Only (4.7%)",    "capivasertib", "SCAR_Only",             "#7c3aed"),
    ("Alpelisib — SCAR Only (0.41%)",      "alpelisib",    "SCAR_Only",             "#0f766e"),
    ("Palbociclib — SCAR Only (0.08%)",    "palbociclib",  "SCAR_Only",             "#2563eb"),
    ("Everolimus — Stomatitis (13.6%)",    "everolimus",   "Stomatitis_Mucositis",  "#d97706"),
    ("Inavolisib — Stomatitis (10.6%)",    "inavolisib",   "Stomatitis_Mucositis",  "#dc2626"),
    ("Alpelisib — Stomatitis (5.8%)",      "alpelisib",    "Stomatitis_Mucositis",  "#ea580c"),
    ("Capivasertib — Stomatitis (2.2%)",   "capivasertib", "Stomatitis_Mucositis",  "#16a34a"),
]
ya = np.arange(len(forest_specs))[::-1]
ax1.axvline(1.0, color="#475569", ls="--", lw=1.0)
for sep in (10.5, 6.5, 3.5):
    ax1.axhline(sep, color="#cbd5e1", ls=":", lw=1.0)

for yi, (lbl, dr, ae, col) in zip(ya, forest_specs):
    rec = bc_lu[(dr, ae)]
    ror, lo, hi = float(rec["ror_or_or"]), float(rec["ci_lo"]), float(rec["ci_hi"])
    ax1.plot([lo, hi], [yi, yi], color=col, lw=2.0)
    ax1.scatter([ror], [yi], color=col, s=36, zorder=3)
    ax1.text(85, yi, f"{ror:.2f} ({lo:.2f}–{hi:.2f})", va="center", fontsize=6.9, color="#0f172a")

ax1.set_xscale("log")
ax1.set_xlim(0.12, 1250)
ax1.set_yticks(ya)
ax1.set_yticklabels([x[0] for x in forest_specs], fontsize=7.4)
ax1.set_xlabel("Breast-Cancer-Stratified Reporting Odds Ratio (ROR, 95% CI, log scale)")
ax1.set_title("A. Breast-Cancer-Stratified FAERS Active Comparators (N = 325,567)")

# Panel B: Exact Two-Sided Fisher Real-World DDIs & Triplet vs. Doublet Contrasts
ddi_specs = [
    ("DKA: PI3K/AKT + SGLT2i",     "PI3K/AKT+SGLT2i",        "PI3K/AKT+Metformin_Only",    "Diabetic_Ketoacidosis", True,  "#dc2626"),
    ("DKA: PI3K/AKT + Metformin",  "PI3K/AKT+SGLT2i",        "PI3K/AKT+Metformin_Only",    "Diabetic_Ketoacidosis", False, "#94a3b8"),
    ("DKA: Alpelisib + SGLT2i",    "Alpelisib+SGLT2i",       "Alpelisib+Metformin_Only",   "Diabetic_Ketoacidosis", True,  "#ea580c"),
    ("DKA: Alpelisib + Metformin", "Alpelisib+SGLT2i",       "Alpelisib+Metformin_Only",   "Diabetic_Ketoacidosis", False, "#94a3b8"),
    ("DKA: Capivasertib + SGLT2i", "Capivasertib+SGLT2i",    "Capivasertib+Metformin_Only","Diabetic_Ketoacidosis", True,  "#b91c1c"),
    ("DKA: Capivasertib + Metf.",  "Capivasertib+SGLT2i",    "Capivasertib+Metformin_Only","Diabetic_Ketoacidosis", False, "#94a3b8"),
    ("DKA: Inavolisib + SGLT2i",   "Inavolisib+SGLT2i",      "Inavolisib+Metformin_Only",  "Diabetic_Ketoacidosis", True,  "#7f1d1d"),
    ("DKA: Inavolisib + Metf.",    "Inavolisib+SGLT2i",      "Inavolisib+Metformin_Only",  "Diabetic_Ketoacidosis", False, "#94a3b8"),
    ("Neutropenia: Inavo+Palbo",   "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant",      "Neutropenia_FN",        True,  "#7c3aed"),
    ("Neutropenia: Alpel+Fulv",    "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant",      "Neutropenia_FN",        False, "#94a3b8"),
    ("Stomatitis: Inavo+Palbo",    "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant",      "Stomatitis_Mucositis",  True,  "#2563eb"),
    ("Stomatitis: Alpel+Fulv",     "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant",      "Stomatitis_Mucositis",  False, "#94a3b8"),
    ("Rash/SCAR: Inavo+Palbo",     "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant",      "Severe_Rash_SCAR",      True,  "#16a34a"),
    ("Rash/SCAR: Alpel+Fulv",      "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant",      "Severe_Rash_SCAR",      False, "#94a3b8"),
]

yb = np.arange(len(ddi_specs))[::-1]
for yi, (lbl, k1, k2, ae, is_exp, col) in zip(yb, ddi_specs):
    rec = ddi_lu[(k1, k2, ae)]
    pct = float(rec["pct"]) if is_exp else float(rec["comp_pct"])
    ax2.barh(yi, pct, color=col, height=0.68)
    if is_exp:
        orr = float(rec["ror_or_or"])
        pv = float(rec["fisher_p"])
        pstr = f"p={pv:.1e}" if pv < 0.001 else f"p={pv:.3f}"
        a_n = f"{int(rec['a'])}/{int(rec['n_drug'])}"
        ax2.text(pct + 0.8, yi, f"{pct:.1f}% ({a_n}; OR {orr:.2f}, {pstr})", va="center", fontsize=6.6, fontweight="bold", color="#0f172a")
    else:
        a_n = f"{int(rec['n_ae_or_comp_a'])}/{int(rec['n_cohort_or_comp_n'])}"
        ax2.text(pct + 0.8, yi, f"{pct:.1f}% ({a_n})", va="center", fontsize=6.6, color="#475569")

ax2.set_yticks(yb)
ax2.set_yticklabels([x[0] for x in ddi_specs], fontsize=7.2)
ax2.set_xlim(0, 74)
ax2.set_xlabel("Event Reporting Share Among Exposed Reports (%)")
ax2.set_title("B. Real-World SGLT2i DKA DDIs & INAVO120 vs. SOLAR-1 Contrasts")
for sep in (11.5, 9.5, 7.5, 5.5, 3.5, 1.5):
    ax2.axhline(sep, color="#e2e8f0", ls=":", lw=0.9)
ax2.axhline(5.5, color="#64748b", ls="--", lw=1.0)

plt.tight_layout()
fig2_p = FIG_DIR / "Figure2_PIK3CA_Stratified_FAERS_Forest_Plot.png"
plt.savefig(fig2_p)
plt.close()

# =====================================================================
# FIGURE 3: 3D PI3Kalpha Lysine Ubiquitination Map + RDKit PROTAC Space
# =====================================================================
lys_data = json.loads((BASE_DIR / ".cache" / "pdb" / "lysine_details.json").read_text(encoding="utf-8"))
with open(BASE_DIR / "pik3ca_protac_candidates.csv") as f:
    protac_rows = list(csv.DictReader(f))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.0), gridspec_kw={"width_ratios": [1.06, 1.08]})

# Panel A: 160-pt Shrake-Rupley SASA vs Distance for 26NH (RLY-2608), 26OH (STX-478), 8EXV (Inavolisib)
ax1.axvspan(8.0, 22.0, color="#dcfce7", alpha=0.45, label="Optimal PROTAC Linker Reach (8–22 Å)")

# Plot 26NH p110a and p85a lysines
l_26nh = lys_data["26NH_XUZ"]["lysines"]
p110_rly = [x for x in l_26nh if x["subunit"] == "p110a" and x["dist_A"] <= 27.0]
p85_rly  = [x for x in l_26nh if x["subunit"] == "p85a" and x["dist_A"] <= 27.0]
l_26oh = [x for x in lys_data["26OH_ZWE"]["lysines"] if x["subunit"] == "p110a" and x["dist_A"] <= 25.0]
l_8exv = [x for x in lys_data["8EXV_X3N"]["lysines"] if x["subunit"] == "p110a" and x["dist_A"] <= 25.0]

ax1.scatter([x["dist_A"] for x in p110_rly], [x["sc_sasa_A2"] for x in p110_rly], s=64, color="#1d4ed8", marker="o", zorder=4, label="26NH RLY-2608 C38 → p110α Lys (43.9% SASA)")
ax1.scatter([x["dist_A"] for x in p85_rly],  [x["sc_sasa_A2"] for x in p85_rly],  s=72, color="#dc2626", marker="D", zorder=5, label="26NH RLY-2608 C38 → p85α/PIK3R1 Lys (n=8)")
ax1.scatter([x["dist_A"] for x in l_26oh],   [x["sc_sasa_A2"] for x in l_26oh],   s=58, color="#0f766e", marker="s", zorder=3, label="26OH STX-478 N4 → p110α Lys (17.6% SASA)")
ax1.scatter([x["dist_A"] for x in l_8exv],   [x["sc_sasa_A2"] for x in l_8exv],   s=58, color="#d97706", marker="^", zorder=3, label="8EXV Inavolisib C1 → p110α Lys (0 p85α)")

# Clean curated annotations (zero overlap)
ann_specs = [
    (p110_rly, 944,  "K944",      "#1e3a8a", (-26, 6)),
    (p110_rly, 942,  "K942",      "#1e3a8a", (-28, -4)),
    (p110_rly, 943,  "K943",      "#1e3a8a", (5, -9)),
    (p110_rly, 1041, "K1041",     "#1e3a8a", (-34, 4)),
    (p85_rly,  363,  "p85:K363",  "#b91c1c", (6, 2)),
    (p85_rly,  593,  "p85:K593",  "#b91c1c", (6, -3)),
    (p85_rly,  447,  "p85:K447",  "#b91c1c", (-48, 4)),
    (l_26oh,  1024,  "K1024",     "#0f766e", (-16, 7)),
    (l_26oh,   942,  "K942 (STX)","#0f766e", (6, 4)),
    (l_8exv,   884,  "K884 (ATP)","#b45309", (-18, -14)),
    (l_8exv,   863,  "K863 (ATP)","#b45309", (-54, -10)),
    (l_8exv,   886,  "K886",      "#b45309", (6, 5)),
]
for lst, rnum, txt, col, ofs in ann_specs:
    hit = [x for x in lst if x["res_num"] == rnum]
    if hit:
        h = hit[0]
        ax1.annotate(txt, (h["dist_A"], h["sc_sasa_A2"]), xytext=ofs, textcoords="offset points", fontsize=6.8, fontweight="bold", color=col)

ax1.set_xlim(7.0, 29.8)
ax1.set_ylim(38, 198)
ax1.set_xlabel("Distance from Solvent-Front Exit Atom to Lysine NZ (Å)")
ax1.set_ylabel("Lysine Side-Chain Shrake–Rupley SASA (Å²)")
ax1.set_title("A. Dual-Subunit (p110α + p85α) Ubiquitination Geometry")
ax1.legend(loc="upper left", fontsize=6.4, frameon=True, framealpha=0.95)

# Panel B: RDKit Exact TPSA vs Crippen cLogP Map
ax2.axvspan(95, 125, color="#fef3c7", alpha=0.45, label="Clinical Small-Molecule Zone (TPSA 101–112 Å²)")
ax2.fill_between([175, 275], 0.2, 4.5, color="#dcfce7", alpha=0.48, label="Optimal Oral bRo5 Degrader Zone (cLogP ≤ 4.5)")

style_map = {
    "Alpelisib (Ref, 4JPS)":       ("Alpelisib\n(4JPS, WT-risk)",       "#ea580c", "D", (-10, -25)),
    "Inavolisib (Ref, 8EXV)":      ("Inavolisib\n(8EXV, WT-risk)",      "#dc2626", "D", (8, -9)),
    "RLY-2608 (Ref, 26NH)":        ("RLY-2608\n(26NH, allosteric)",     "#1d4ed8", "D", (8, -6)),
    "STX-478 (Ref, 26OH)":         ("STX-478\n(26OH, MW 401)",          "#0f766e", "D", (8, 5)),
    "PIK3CA-PROTAC-1 (RLY-CRBN)":  ("PROTAC-1\n(RLY-CRBN)",             "#1d4ed8", "o", (-64, 5)),
    "PIK3CA-PROTAC-2 (RLY-VHL)":   ("PROTAC-2\n(RLY-VHL)",              "#1e3a8a", "s", (7, -8)),
    "PIK3CA-PROTAC-3 (STX-CRBN)":  ("PROTAC-3 (Lead)\n(STX-CRBN, 814 Da)", "#047857", "o", (-46, -26)),
    "PIK3CA-PROTAC-4 (STX-VHL)":   ("PROTAC-4\n(STX-VHL,\nPalbo-safe)", "#0f766e", "s", (7, -6)),
    "PIK3CA-PROTAC-5 (Inavo-CRBN)":("PROTAC-5\n(Inavo-CRBN Ctrl)",      "#7c3aed", "^", (7, -6)),
    "PIK3CA-PROTAC-6 (Alpel-VHL)": ("PROTAC-6\n(Alpel-VHL Ctrl)",       "#9333ea", "^", (-78, -16)),
}

for r in protac_rows:
    nm = r["candidate"]
    tp, lp = float(r["tpsa"]), float(r["clogp"])
    lbl, col, mk, ofs = style_map[nm]
    ax2.scatter([tp], [lp], s=74, color=col, marker=mk, zorder=4, edgecolor="white", lw=0.7)
    ax2.annotate(lbl, (tp, lp), xytext=ofs, textcoords="offset points", fontsize=6.6, fontweight="bold", color=col)

ax2.set_xlim(90, 278)
ax2.set_ylim(0.2, 8.9)
ax2.set_xlabel("RDKit Exact Topological Polar Surface Area — TPSA (Å²)")
ax2.set_ylabel("RDKit Crippen Lipophilicity — cLogP")
ax2.set_title("B. Clinical Scaffolds vs. Allosteric & Orthosteric PROTAC Space")
ax2.legend(loc="lower right", fontsize=6.4, frameon=True, framealpha=0.95)

plt.tight_layout()
fig3_p = FIG_DIR / "Figure3_PIK3CA_3D_Allosteric_and_Degrader_Map.png"
plt.savefig(fig3_p)
plt.close()

print("Generated 300-DPI figures:")
for fp in (fig1_p, fig2_p, fig3_p):
    print(" ", fp, f"({fp.stat().st_size // 1024} KB)")
