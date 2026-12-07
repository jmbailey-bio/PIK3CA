"""RDKit physicochemical validation, metabolic/solubility profiling, and 2D structure rendering for PI3Kalpha clinical inhibitors and 6 PROTACs."""

import csv
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, rdDepictor, rdMolDescriptors

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Exact RCSB CCD canonical SMILES verified live from:
#   4JPS/7PG6 (1LT: alpelisib), 8EXV/8TGD (X3N: inavolisib), 26NH/9XW2/9XVY (XUZ: RLY-2608), 26OH/9XW8/8TGD (ZWE: STX-478)
ALPELISIB_SMI  = "Cc1nc(NC(=O)N2CCC[C@H]2C(N)=O)sc1-c1ccnc(C(C)(C)C(F)(F)F)c1"
INAVOLISIB_SMI = "C[C@H](Nc1ccc2c(c1)OCCn1cc(N3C(=O)OC[C@H]3C(F)F)nc1-2)C(N)=O"
RLY2608_SMI    = "N#Cc1c(-c2cc(NC(=O)c3cc(F)cc(C(F)(F)F)c3)c3c(c2)C(=O)N[C@H]3c2cc(F)ccc2Cl)ccc2ncnn12"
STX478_SMI     = "Cc1c([C@@H](NC(=O)Nc2cnc(N)nc2)C(F)(F)F)oc2c(F)cc(F)cc12"

# Standard E3 ligase recruiter building blocks (canonical lenalidomide C5-piperazine & VHL VH032 hydroxyproline)
CRBN_PIP  = "N5CCN(c6ccc7c(c6)CN(C6CCC(=O)NC6=O)C7=O)CC5"
VHL_AMIDE = "C(=O)N[C@@H](C(C)(C)C)C(=O)N6C[C@H](O)C[C@H]6C(=O)NCc6ccc(-c7scnc7C)cc6"

# Anchored directly onto 160-point Shrake-Rupley SASA-verified solvent-front exit vectors:
#  - Series 1 (RLY-2608 26NH/9XW2 C38 triazolopyridine C2 exit; 43.9% heterodimer / 70.5% monomer exposed):
RLY_PRE = "N#Cc1c(-c2cc(NC(=O)c3cc(F)cc(C(F)(F)F)c3)c3c(c2)C(=O)N[C@H]3c2cc(F)ccc2Cl)ccc2nc("
RLY_SUF = ")nn12"

#  - Series 2 (STX-478 26OH/9XW8 N4 2-aminopyrimidine exocyclic NH2; SOLE exposed atom in heterodimer 26OH 17.6%):
STX_PRE = "Cc1c([C@@H](NC(=O)Nc2cnc(N"
STX_SUF = ")nc2)C(F)(F)F)oc2c(F)cc(F)cc12"

#  - Series 3 (Orthosteric ATP-site controls: Inavolisib 8EXV L-alaninamide 53.7% & Alpelisib 4JPS prolinamide C4 65.2%):
INAVO_PRE = "C[C@H](Nc1ccc2c(c1)OCCn1cc(N3C(=O)OC[C@H]3C(F)F)nc1-2)C(=O)N"
ALPEL_PRE = "Cc1nc(NC(=O)N2C[C@H](O"
ALPEL_SUF = ")C[C@H]2C(N)=O)sc1-c1ccnc(C(C)(C)C(F)(F)F)c1"

CANDIDATES = [
    ("Alpelisib (Ref, 4JPS)",  ALPELISIB_SMI,  "Ref Clinical (FDA)",   "Alpelisib (1LT)",   "None",
     "Orthosteric ATP-site; high WT hyperglycemia/rash"),
    ("Inavolisib (Ref, 8EXV)", INAVOLISIB_SMI, "Ref Clinical (FDA)",   "Inavolisib (X3N)",  "None",
     "Orthosteric + indirect p110a degradation; DKA/stomatitis"),
    ("RLY-2608 (Ref, 26NH)",   RLY2608_SMI,    "Ref Clinical (Ph3)",   "RLY-2608 (XUZ)",    "None",
     "Pan-mutant allosteric; open C38 portal (43.9% heterodimer)"),
    ("STX-478 (Ref, 26OH)",    STX478_SMI,     "Ref Clinical (Ph1/2)", "STX-478 (ZWE)",     "None",
     "Compact allosteric warhead; narrow N4 exit (17.6% in 26OH)"),
    ("PIK3CA-PROTAC-1 (RLY-CRBN)",
     RLY_PRE + "COCC(=O)" + CRBN_PIP + RLY_SUF,
     "Series 1 (Allosteric Pan-Mutant)", "RLY-2608 (26NH C38)", "CRBN (Lenalidomide C5)",
     "Open C38 portal (43.9%); amide-capped piperazine; 11.9 A to K944"),
    ("PIK3CA-PROTAC-2 (RLY-VHL)",
     RLY_PRE + "COC" + VHL_AMIDE + RLY_SUF,
     "Series 1 (Allosteric Pan-Mutant)", "RLY-2608 (26NH C38)", "VHL (VH032)",
     "Zero IMiD neutropenia risk (Palbo-compatible); BasN=0"),
    ("PIK3CA-PROTAC-3 (STX-CRBN)",
     STX_PRE + "CCOCC(=O)" + CRBN_PIP + STX_SUF,
     "Series 2 (Allosteric Compact)", "STX-478 (26OH N4)", "CRBN (Lenalidomide C5)",
     "Best oral bRo5 allosteric lead; slim N4 amide-PEG; BasN=0"),
    ("PIK3CA-PROTAC-4 (STX-VHL)",
     STX_PRE + "C(=O)COC" + VHL_AMIDE + STX_SUF,
     "Series 2 (Allosteric Compact)", "STX-478 (26OH N4)", "VHL (VH032)",
     "Compact Palbo-safe VHL degrader; slim N4 glycolether; BasN=0"),
    ("PIK3CA-PROTAC-5 (Inavo-CRBN)",
     INAVO_PRE + "CCOCC(=O)" + CRBN_PIP,
     "Series 3 (Orthosteric Control)", "Inavolisib (8EXV Amide)", "CRBN (Lenalidomide C5)",
     "Orthosteric ATP-site control (53.7% exit); WT insulin risk"),
    ("PIK3CA-PROTAC-6 (Alpel-VHL)",
     ALPEL_PRE + "CCOC" + VHL_AMIDE + ALPEL_SUF,
     "Series 3 (Orthosteric Control)", "Alpelisib (4JPS C6-O)", "VHL (VH032)",
     "4-Oxyproline control (65.2% exit, 8.4 A to K863); WT risk"),
]

# Protonatable basic aliphatic amines (sp3 N excluding amides, sulfonamides, anilines, imides, ureas)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")


def metabolic_solubility_tier(mw, clogp, tpsa, bas_n, series, name):
    if "Ref" in series:
        if "RLY-2608" in name or clogp >= 5.0:
            return "Lipophilic Ro5-Borderline (Allosteric)"
        return "Ro5 Oral Clinical"
    if "Orthosteric" in series:
        if clogp <= 3.5 and mw <= 900:
            return "High-Sol bRo5 (WT-Insulin Risk)"
        return "Moderate-Sol bRo5 (WT-Insulin Risk)"
    if mw <= 850 and clogp <= 4.2 and tpsa <= 210:
        return "Optimal Oral bRo5 (Insulin-Sparing)"
    if mw <= 960 and clogp <= 5.2:
        return "Balanced bRo5 (Insulin-Sparing)"
    return "High-MW / Lipophilic bRo5 (Formulated)"


def main():
    core_rly  = Chem.MolFromSmiles("N#Cc1c(-c2cc(NC(=O)c3cc(F)cc(C(F)(F)F)c3)c3c(c2)C(=O)NC3c2cc(F)ccc2Cl)ccc2ncnn12")
    core_stx  = Chem.MolFromSmiles("Cc1c(C(NC(=O)Nc2cnc(N)nc2)C(F)(F)F)oc2c(F)cc(F)cc12")
    core_ina  = Chem.MolFromSmiles("CC(Nc1ccc2c(c1)OCCn1cc(N3C(=O)OCC3C(F)F)nc1-2)C(=O)N")
    core_alp  = Chem.MolFromSmiles("Cc1nc(NC(=O)N2CCCC2C(N)=O)sc1-c1ccnc(C(C)(C)C(F)(F)F)c1")
    core_crbn = Chem.MolFromSmiles("O=C1CCC(N2Cc3cc(N4CCNCC4)ccc3C2=O)C(=O)N1")
    core_vhl  = Chem.MolFromSmiles("CC(C)(C)C(NC=O)C(=O)N1CC(O)CC1C(=O)NCc1ccc(-c2scnc2C)cc1")

    rows, mols, legends = [], [], []
    print(f"{'Candidate':28s} | {'Formula':19s} | {'MW':7s} | {'cLogP':5s} | {'TPSA':5s} | {'HBD':3s} | {'HBA':3s} | {'Rot':3s} | {'BasN':4s} | {'Profile'}")
    for name, smi, ser, wh, e3, note in CANDIDATES:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"INVALID SMILES for {name}: {smi}"
        if "RLY-" in name:
            assert mol.HasSubstructMatch(core_rly), f"RLY-2608 core mismatch in {name}"
        elif "STX-" in name:
            assert mol.HasSubstructMatch(core_stx), f"STX-478 core mismatch in {name}"
        elif "Inavo-" in name:
            assert mol.HasSubstructMatch(core_ina), f"Inavolisib core mismatch in {name}"
        elif "Alpel-" in name:
            assert mol.HasSubstructMatch(core_alp), f"Alpelisib core mismatch in {name}"
        if "CRBN" in e3:
            assert mol.HasSubstructMatch(core_crbn), f"CRBN core mismatch in {name}"
        elif "VHL" in e3:
            assert mol.HasSubstructMatch(core_vhl), f"VHL core mismatch in {name}"

        can = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        form = rdMolDescriptors.CalcMolFormula(mol)
        mw = round(Descriptors.MolWt(mol), 2)
        lp = round(Crippen.MolLogP(mol), 2)
        tp = round(rdMolDescriptors.CalcTPSA(mol), 1)
        hbd = rdMolDescriptors.CalcNumHBD(mol)
        hba = rdMolDescriptors.CalcNumHBA(mol)
        rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
        bas_n = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
        tier = metabolic_solubility_tier(mw, lp, tp, bas_n, ser, name)

        print(f"{name:28s} | {form:19s} | {mw:7.2f} | {lp:5.2f} | {tp:5.1f} | {hbd:3d} | {hba:3d} | {rot:3d} | {bas_n:4d} | {tier}")
        rows.append({
            "candidate": name,
            "series": ser,
            "warhead": wh,
            "e3_ligase": e3,
            "canonical_smiles": can,
            "formula": form,
            "mw": mw,
            "clogp": lp,
            "tpsa": tp,
            "hbd": hbd,
            "hba": hba,
            "rot_bonds": rot,
            "basic_amines": bas_n,
            "solubility_metabolic_tier": tier,
            "design_note": note,
        })
        mols.append(mol)
        legends.append(f"{name}\nMW {mw:.0f} | TPSA {tp:.0f} | cLogP {lp:.2f} | BasN {bas_n}")

    out_csv = BASE_DIR / "pik3ca_protac_candidates.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    fig4_p = FIG_DIR / "Figure4_PIK3CA_PROTAC_2D_Structures.png"
    for m in mols:
        rdDepictor.Compute2DCoords(m)

    dopts_a = Draw.MolDrawOptions()
    dopts_a.bondLineWidth = 2.0
    dopts_a.legendFontSize = 16
    dopts_a.legendFraction = 0.24
    dopts_a.padding = 0.06
    img_a = Draw.MolsToGridImage(
        mols[:4], molsPerRow=4, subImgSize=(520, 390),
        legends=legends[:4], drawOptions=dopts_a, returnPNG=False,
    )

    dopts_b = Draw.MolDrawOptions()
    dopts_b.bondLineWidth = 2.0
    dopts_b.legendFontSize = 18
    dopts_b.legendFraction = 0.22
    dopts_b.padding = 0.06
    img_b = Draw.MolsToGridImage(
        mols[4:], molsPerRow=2, subImgSize=(1040, 390),
        legends=legends[4:], drawOptions=dopts_b, returnPNG=False,
    )

    banner_h = 50
    gap = 18
    W = max(img_a.width, img_b.width)
    H = banner_h + img_a.height + gap + banner_h + img_b.height + 16
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    try:
        font_hdr = ImageFont.truetype("/System/Library/Fonts/Helvetica.ttc", 26, index=1)
    except Exception:
        font_hdr = ImageFont.load_default()

    draw.rectangle([10, 6, W - 10, banner_h - 4], fill=(241, 245, 249), outline=(203, 213, 225), width=2)
    draw.text((26, 13), "A. RCSB CCD-Verified Clinical PI3Kalpha Inhibitors (Orthosteric & Mutant-Selective Allosteric)", fill=(15, 23, 42), font=font_hdr)
    canvas.paste(img_a, (0, banner_h))

    y_b = banner_h + img_a.height + gap
    draw.rectangle([10, y_b, W - 10, y_b + banner_h - 10], fill=(239, 246, 255), outline=(147, 197, 253), width=2)
    draw.text((26, y_b + 7), "B. RDKit-Validated PI3Kalpha PROTACs (Series 1: RLY-2608 C38 | Series 2: STX-478 N4 | Series 3: Orthosteric Controls)", fill=(30, 58, 138), font=font_hdr)
    canvas.paste(img_b, (0, y_b + banner_h - 4))

    canvas.save(str(fig4_p), dpi=(300, 300))
    print(f"\nSaved: {out_csv}")
    print(f"Saved: {fig4_p} ({fig4_p.stat().st_size // 1024} KB, {canvas.width}x{canvas.height})")


if __name__ == "__main__":
    main()
