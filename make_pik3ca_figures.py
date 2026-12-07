"""Generate 300-DPI publication Figures 1-3 dynamically from tracked CSV datasets for the PIK3CA Verified AI Target-Triage preprint."""

import csv
from collections import defaultdict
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
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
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

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.4), gridspec_kw={"width_ratios": [1.04, 1.42]})

# Panel A: 14 key genes in N = 29 breast PIK3CA-dependent lines (correlations across N = 53 breast lines)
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
ax1.set_xticks([0, 20, 40, 60, 80, 100])
ax1.spines["bottom"].set_bounds(0, 100)
ax1.set_xlabel("% Dependent in Breast PIK3CA-Addicted Lines (geneEffect < −0.5)")
ax1.set_title("A. Broad DepMap Breast PIK3CA-Dep (N = 29/53; *r ≥ 0.35)")
for yi, pct, med, r in zip(y, dep_pcts, dep_meds, dep_rs):
    r_txt = f" r={r:+.2f}" if r >= 0.30 else ""
    ax1.text(pct + 2.2, yi, f"{pct:.1f}% ({med:+.2f}){r_txt}", va="center", fontsize=7.0, color="#1e293b")

# Panel B: 3-Cohort Human Breast Cancer RNA-seq Empirical Log2FC Heatmap (54 profiles displayed / 90 loaded)
hm_genes = [
    "ERBB3", "FOXO1", "FOXO3", "INSR", "IGF1R", "PIK3IP1", "TXNIP", "PTEN",
    "PIK3CA", "AKT1", "ESR1", "PGR", "GREB1",
    "CCND1", "MKI67", "SCD", "ACLY", "MCL1",
]
hm_specs = [
    ("GSE255765_MCF7",   "Inavolisib_vs_DMSO",              "MCF-7\nInavo\n(n=8)"),
    ("GSE255765_MCF7",   "Giredestrant+Inavolisib_vs_DMSO", "MCF-7\nGir+Ina\n(n=8)"),
    ("GSE255765_MCF7",   "Triplet_Palbo+Gir+Inavo_vs_DMSO", "MCF-7\nTriplet\n(n=8)"),
    ("GSE345875_SUM159", "Inavolisib_vs_DMSO",              "SUM159\n(TNBC)\nInavo (n=4)"),
    ("GSE345875_SUM159", "Inavolisib+ZEN3694_vs_DMSO",      "SUM159\n(TNBC)\nIna+BETi"),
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
ax2.set_xticklabels([x[2] for x in hm_specs], fontsize=7.2, fontweight="bold")
ax2.set_yticks(range(len(hm_genes)))
ax2.set_yticklabels(hm_genes, fontweight="bold", fontsize=7.9)
ax2.set_title("B. Human Breast Cancer PI3Kα Audit (3 GEO Cohorts; 54/90 Profiles Shown)")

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
cbar.set_label("Log2 Fold-Change vs. DMSO (* q<0.05, ** q<0.01, *** q<0.001)", fontsize=7.4)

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
    (r["cohort"], r["drug"], r["comparator"], r["ae"]): r
    for r in faers_rows
    if r["section"] == "ddi_fisher"
}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.9), gridspec_kw={"width_ratios": [1.14, 1.12]})

# Panel A: Strictly Breast-Cancer-Stratified FAERS (N = 325,567)
def bc_pct(dr, ae, digits=1):
    return f"{float(bc_lu[(dr, ae)]['pct']):.{digits}f}%"

forest_specs = [
    (f"Inavolisib — Hyperglycemia ({bc_pct('inavolisib','Hyperglycemia')})",             "inavolisib",   "Hyperglycemia",        "#dc2626"),
    (f"Alpelisib — Hyperglycemia ({bc_pct('alpelisib','Hyperglycemia')})",               "alpelisib",    "Hyperglycemia",        "#ea580c"),
    (f"Capivasertib — Hyperglycemia ({bc_pct('capivasertib','Hyperglycemia')})",         "capivasertib", "Hyperglycemia",        "#d97706"),
    (f"Everolimus — Hyperglycemia ({bc_pct('everolimus','Hyperglycemia')})",             "everolimus",   "Hyperglycemia",        "#64748b"),
    (f"Palbociclib — Hyperglycemia ({bc_pct('palbociclib','Hyperglycemia')})",           "palbociclib",  "Hyperglycemia",        "#2563eb"),
    (f"Inavolisib — Pure DKA ({bc_pct('inavolisib','Pure_DKA')})",                       "inavolisib",   "Pure_DKA",             "#dc2626"),
    (f"Capivasertib — Pure DKA ({bc_pct('capivasertib','Pure_DKA')}, 34% fatal)",        "capivasertib", "Pure_DKA",             "#b91c1c"),
    (f"Alpelisib — Pure DKA ({bc_pct('alpelisib','Pure_DKA')})",                         "alpelisib",    "Pure_DKA",             "#ea580c"),
    (f"Everolimus — Pure DKA ({bc_pct('everolimus','Pure_DKA',2)})",                     "everolimus",   "Pure_DKA",             "#64748b"),
    (f"Capivasertib — SCAR Only ({bc_pct('capivasertib','SCAR_Only')})",                 "capivasertib", "SCAR_Only",            "#7c3aed"),
    (f"Alpelisib — SCAR Only ({bc_pct('alpelisib','SCAR_Only',2)})",                     "alpelisib",    "SCAR_Only",            "#0f766e"),
    (f"Palbociclib — SCAR Only ({bc_pct('palbociclib','SCAR_Only',2)})",                 "palbociclib",  "SCAR_Only",            "#2563eb"),
    (f"Everolimus — Stomatitis ({bc_pct('everolimus','Stomatitis_Mucositis')})",         "everolimus",   "Stomatitis_Mucositis", "#d97706"),
    (f"Inavolisib — Stomatitis ({bc_pct('inavolisib','Stomatitis_Mucositis')})",         "inavolisib",   "Stomatitis_Mucositis", "#dc2626"),
    (f"Alpelisib — Stomatitis ({bc_pct('alpelisib','Stomatitis_Mucositis')})",           "alpelisib",    "Stomatitis_Mucositis", "#ea580c"),
    (f"Capivasertib — Stomatitis ({bc_pct('capivasertib','Stomatitis_Mucositis')})",     "capivasertib", "Stomatitis_Mucositis", "#16a34a"),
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
    ax1.text(85, yi, f"{ror:.2f} ({lo:.2f}–{hi:.2f})", va="center", fontsize=6.8, color="#0f172a")

ax1.set_xscale("log")
ax1.set_xlim(0.12, 1300)
ax1.set_yticks(ya)
ax1.set_yticklabels([x[0] for x in forest_specs], fontsize=7.2)
ax1.set_xlabel("Breast-Cancer-Stratified Reporting Odds Ratio (ROR, 95% CI, log scale)")
ax1.set_title("A. Breast-Cancer-Stratified FAERS Active Comparators (N = 325,567)")

# Panel B: Pure DKA (Breast-Only & Global) + Composite DKA/HHNKS + Regimen Contrasts
ddi_specs = [
    ("Breast Pure DKA: PI3K/AKT+SGLT2i",  "BreastCancer_AnyRole", "PI3K/AKT+SGLT2i",        "PI3K/AKT+Metformin_Only",     "Pure_DKA",             True,  "#b91c1c"),
    ("Breast Pure DKA: PI3K/AKT+Metf.",   "BreastCancer_AnyRole", "PI3K/AKT+SGLT2i",        "PI3K/AKT+Metformin_Only",     "Pure_DKA",             False, "#94a3b8"),
    ("Global Pure DKA: PI3K/AKT+SGLT2i",  "RealWorld_AnyRole",    "PI3K/AKT+SGLT2i",        "PI3K/AKT+Metformin_Only",     "Pure_DKA",             True,  "#dc2626"),
    ("Global Pure DKA: PI3K/AKT+Metf.",   "RealWorld_AnyRole",    "PI3K/AKT+SGLT2i",        "PI3K/AKT+Metformin_Only",     "Pure_DKA",             False, "#94a3b8"),
    ("Global Pure DKA: Alpelisib+SGLT2i", "RealWorld_AnyRole",    "Alpelisib+SGLT2i",       "Alpelisib+Metformin_Only",    "Pure_DKA",             True,  "#ea580c"),
    ("Global Pure DKA: Alpelisib+Metf.",  "RealWorld_AnyRole",    "Alpelisib+SGLT2i",       "Alpelisib+Metformin_Only",    "Pure_DKA",             False, "#94a3b8"),
    ("Global Pure DKA: Inavo+SGLT2i",     "RealWorld_AnyRole",    "Inavolisib+SGLT2i",      "Inavolisib+Metformin_Only",   "Pure_DKA",             True,  "#7f1d1d"),
    ("Global Pure DKA: Inavo+Metf.",      "RealWorld_AnyRole",    "Inavolisib+SGLT2i",      "Inavolisib+Metformin_Only",   "Pure_DKA",             False, "#94a3b8"),
    ("Global Pure DKA: Capiv+SGLT2i*",    "RealWorld_AnyRole",    "Capivasertib+SGLT2i",    "Capivasertib+Metformin_Only", "Pure_DKA",             True,  "#f59e0b"),
    ("Global DKA/HHNKS: Capiv+SGLT2i*",   "RealWorld_AnyRole",    "Capivasertib+SGLT2i",    "Capivasertib+Metformin_Only", "DKA_HHNKS",            True,  "#d97706"),
    ("Neutropenia: Inavo+Palbo",          "RealWorld_AnyRole",    "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant",       "Neutropenia_FN",       True,  "#7c3aed"),
    ("Neutropenia: Alpel+Fulv",           "RealWorld_AnyRole",    "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant",       "Neutropenia_FN",       False, "#94a3b8"),
    ("Stomatitis: Inavo+Palbo",           "RealWorld_AnyRole",    "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant",       "Stomatitis_Mucositis", True,  "#2563eb"),
    ("Stomatitis: Alpel+Fulv",            "RealWorld_AnyRole",    "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant",       "Stomatitis_Mucositis", False, "#94a3b8"),
    ("Rash/SCAR: Inavo+Palbo",            "RealWorld_AnyRole",    "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant",       "Severe_Rash_SCAR",     True,  "#16a34a"),
    ("Rash/SCAR: Alpel+Fulv",             "RealWorld_AnyRole",    "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant",       "Severe_Rash_SCAR",     False, "#94a3b8"),
]

yb = np.arange(len(ddi_specs))[::-1]
for yi, (lbl, coh, k1, k2, ae, is_exp, col) in zip(yb, ddi_specs):
    rec = ddi_lu[(coh, k1, k2, ae)]
    pct = float(rec["pct"]) if is_exp else float(rec["comp_pct"])
    ax2.barh(yi, pct, color=col, height=0.68)
    if is_exp:
        orr = float(rec["ror_or_or"])
        pv = float(rec["fisher_p"])
        pstr = f"p={pv:.1e}" if pv < 0.001 else (f"p={pv:.3f}, NS" if (0.05 <= pv < 0.2) else (f"p={pv:.2f}, NS" if pv >= 0.2 else f"p={pv:.3f}"))
        a_n = f"{int(rec['a'])}/{int(rec['n_drug'])}"
        ax2.text(pct + 0.9, yi, f"{pct:.1f}% ({a_n}; OR {orr:.2f}, {pstr})", va="center", fontsize=6.1, fontweight="bold", color="#0f172a")
    else:
        a_n = f"{int(rec['n_ae_or_comp_a'])}/{int(rec['n_cohort_or_comp_n'])}"
        ax2.text(pct + 0.9, yi, f"{pct:.1f}% ({a_n})", va="center", fontsize=6.1, color="#475569")

ax2.set_yticks(yb)
ax2.set_yticklabels([x[0] for x in ddi_specs], fontsize=6.9)
ax2.set_xlim(0, 96)
ax2.set_xticks([0, 10, 20, 30, 40, 50, 60, 70, 80, 90])
ax2.spines["bottom"].set_bounds(0, 90)
ax2.set_xlabel("Event Reporting Share Among Exposed Reports (%)  [*Capiv Metf ref: 3.2% (2/63)]")
ax2.set_title("B. Real-World Pure DKA vs. DKA/HHNKS DDIs & Regimen Contrasts")
for sep in (13.5, 11.5, 9.5, 7.5, 5.5, 3.5, 1.5):
    ax2.axhline(sep, color="#e2e8f0", ls=":", lw=0.9)
ax2.axhline(5.5, color="#64748b", ls="--", lw=1.0)

plt.tight_layout()
fig2_p = FIG_DIR / "Figure2_PIK3CA_Stratified_FAERS_Forest_Plot.png"
plt.savefig(fig2_p)
plt.close()

# =====================================================================
# FIGURE 3: 3D PI3Kalpha Lysine Ubiquitination Map + RDKit PROTAC Space
# (Loads EXCLUSIVELY from tracked CSVs: pik3ca_pdb_lysines.csv & pik3ca_protac_candidates.csv)
# =====================================================================
lys_by_key = defaultdict(list)
with open(BASE_DIR / "pik3ca_pdb_lysines.csv") as f:
    for r in csv.DictReader(f):
        lys_by_key[r["complex_key"]].append({
            "subunit": r["subunit"],
            "res_num": int(r["res_num"]),
            "dist_A": float(r["dist_A"]),
            "sc_sasa_A2": float(r["sc_sasa_A2"]),
        })

with open(BASE_DIR / "pik3ca_protac_candidates.csv") as f:
    protac_rows = list(csv.DictReader(f))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.1), gridspec_kw={"width_ratios": [1.06, 1.08]})

# Panel A: 160-pt Shrake-Rupley SASA vs Distance across HETERODIMER structures (26NH, 26OH, 8TGD X3N) up to 30 A
ax1.axvspan(8.0, 22.0, color="#dcfce7", alpha=0.45, label="Typical PROTAC Linker Reach (8–22 Å)")

p110_rly = [x for x in lys_by_key["26NH_XUZ"] if x["subunit"] == "p110a"]
p85_rly  = [x for x in lys_by_key["26NH_XUZ"] if x["subunit"] == "p85a"]
l_26oh   = [x for x in lys_by_key["26OH_ZWE"] if x["subunit"] == "p110a"]
l_8tgd_x = [x for x in lys_by_key["8TGD_X3N"] if x["subunit"] == "p110a"]
p85_8tgd_x = [x for x in lys_by_key["8TGD_X3N"] if x["subunit"] == "p85a"]
assert len(p85_8tgd_x) == 0, "Expected 0 p85a lysines within 30 A of 8TGD X3N C1"

ax1.scatter([x["dist_A"] for x in p110_rly], [x["sc_sasa_A2"] for x in p110_rly], s=60, color="#1d4ed8", marker="o", zorder=4, label=f"26NH RLY-2608 C38 → p110α Lys (n={len(p110_rly)}, 43.9% SASA)")
ax1.scatter([x["dist_A"] for x in p85_rly],  [x["sc_sasa_A2"] for x in p85_rly],  s=68, color="#dc2626", marker="D", zorder=5, label=f"26NH RLY-2608 C38 → p85α/PIK3R1 Lys (n={len(p85_rly)})")
ax1.scatter([x["dist_A"] for x in l_26oh],   [x["sc_sasa_A2"] for x in l_26oh],   s=56, color="#0f766e", marker="s", zorder=3, label=f"26OH STX-478 N4 → p110α Lys (n={len(l_26oh)}, 17.6% SASA)")
ax1.scatter([x["dist_A"] for x in l_8tgd_x], [x["sc_sasa_A2"] for x in l_8tgd_x], s=56, color="#d97706", marker="^", zorder=3, label=f"8TGD Inavolisib C1 → p110α Lys (n={len(l_8tgd_x)}; 0 p85α)")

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
    (l_8tgd_x, 863,  "K863 (ATP)","#b45309", (-18, -14)),
    (l_8tgd_x, 884,  "K884 (ATP)","#b45309", (6, -9)),
    (l_8tgd_x, 924,  "K924",      "#b45309", (6, -3)),
]
for lst, rnum, txt, col, ofs in ann_specs:
    hit = [x for x in lst if x["res_num"] == rnum]
    if hit:
        h = hit[0]
        ax1.annotate(txt, (h["dist_A"], h["sc_sasa_A2"]), xytext=ofs, textcoords="offset points", fontsize=6.7, fontweight="bold", color=col)

ax1.set_xlim(7.0, 31.2)
ax1.set_ylim(36, 202)
ax1.set_xlabel("Distance from Solvent-Front Exit Atom to Lysine NZ (Å; ≤30 Å cutoff)")
ax1.set_ylabel("Lysine Side-Chain Shrake–Rupley SASA (Å²)")
ax1.set_title("A. Heterodimer Dual-Subunit (p110α + p85α) Lysine Geometry")
ax1.legend(loc="upper left", fontsize=6.2, frameon=True, framealpha=0.95)

# Panel B: RDKit Exact TPSA vs Crippen cLogP Map
ax2.axvspan(95, 125, color="#fef3c7", alpha=0.45, label="Clinical Small-Molecule Zone (TPSA 101–112 Å²)")
ax2.fill_between([175, 275], 0.2, 4.5, color="#dcfce7", alpha=0.48, label="Low-cLogP bRo5 Degrader Zone (cLogP ≤ 4.5)")

style_map = {
    "Alpelisib (Ref, 4JPS)":       ("Alpelisib\n(4JPS, ortho)",          "#ea580c", "D", (-10, -25)),
    "Inavolisib (Ref, 8EXV)":      ("Inavolisib\n(8EXV, ortho)",         "#dc2626", "D", (8, -9)),
    "RLY-2608 (Ref, 26NH)":        ("RLY-2608\n(26NH, allosteric)",      "#1d4ed8", "D", (8, -6)),
    "STX-478 (Ref, 26OH)":         ("STX-478\n(26OH, MW 401)",           "#0f766e", "D", (8, 5)),
    "PIK3CA-PROTAC-1 (RLY-CRBN)":  ("PROTAC-1\n(RLY-CRBN)",              "#1d4ed8", "o", (-64, 5)),
    "PIK3CA-PROTAC-2 (RLY-VHL)":   ("PROTAC-2\n(RLY-VHL)",               "#1e3a8a", "s", (7, -8)),
    "PIK3CA-PROTAC-3 (STX-CRBN)":  ("PROTAC-3\n(STX-CRBN, 814 Da)",      "#047857", "o", (-46, -26)),
    "PIK3CA-PROTAC-4 (STX-VHL)":   ("PROTAC-4\n(STX-VHL,\nnon-IMiD)",    "#0f766e", "s", (7, -6)),
    "PIK3CA-PROTAC-5 (Inavo-CRBN)":("PROTAC-5\n(Inavo-CRBN C1)",         "#7c3aed", "^", (7, -8)),
    "PIK3CA-PROTAC-6 (Alpel-VHL)": ("PROTAC-6\n(Alpel-VHL C6)",          "#9333ea", "^", (-76, -18)),
}

for r in protac_rows:
    nm = r["candidate"]
    tp, lp = float(r["tpsa"]), float(r["clogp"])
    lbl, col, mk, ofs = style_map[nm]
    ax2.scatter([tp], [lp], s=74, color=col, marker=mk, zorder=4, edgecolor="white", lw=0.7)
    ax2.annotate(lbl, (tp, lp), xytext=ofs, textcoords="offset points", fontsize=6.5, fontweight="bold", color=col)

ax2.set_xlim(90, 278)
ax2.set_ylim(0.2, 8.9)
ax2.set_xlabel("RDKit Exact Topological Polar Surface Area — TPSA (Å²)")
ax2.set_ylabel("RDKit Crippen Lipophilicity — cLogP")
ax2.set_title("B. Clinical Scaffolds vs. Allosteric & Orthosteric PROTAC Space")
ax2.legend(loc="lower right", fontsize=6.2, frameon=True, framealpha=0.95)

plt.tight_layout()
fig3_p = FIG_DIR / "Figure3_PIK3CA_3D_Allosteric_and_Degrader_Map.png"
plt.savefig(fig3_p)
plt.close()

print("Generated 300-DPI figures:")
for fp in (fig1_p, fig2_p, fig3_p):
    print(" ", fp, f"({fp.stat().st_size // 1024} KB)")
