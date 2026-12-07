"""RDKit physicochemical validation, programmatic CCD exit-atom verification, and 2D structure rendering for PI3Kalpha clinical inhibitors and 6 PROTACs."""

import csv
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, rdCoordGen, rdDepictor, rdMolDescriptors

import pdb_pik3ca_structure_sasa as sasa_mod

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Exact RCSB CCD canonical SMILES verified live from:
#   4JPS/7PG6 (1LT: alpelisib), 8EXV/8TGD (X3N: inavolisib), 26NH/9XW2/9XVY (XUZ: RLY-2608), 26OH/9XW8/8TGD (ZWE: STX-478)
ALPELISIB_SMI  = "Cc1nc(NC(=O)N2CCC[C@H]2C(N)=O)sc1-c1ccnc(C(C)(C)C(F)(F)F)c1"
INAVOLISIB_SMI = "C[C@H](Nc1ccc2c(c1)OCCn1cc(N3C(=O)OC[C@H]3C(F)F)nc1-2)C(N)=O"
RLY2608_SMI    = "N#Cc1c(-c2cc(NC(=O)c3cc(F)cc(C(F)(F)F)c3)c3c(c2)C(=O)N[C@H]3c2cc(F)ccc2Cl)ccc2ncnn12"
STX478_SMI     = "Cc1c([C@@H](NC(=O)Nc2cnc(N)nc2)C(F)(F)F)oc2c(F)cc(F)cc12"

# Standard E3 ligase recruiter building blocks:
#  - Lenalidomide C5-piperazine (intentionally racemic glutarimide stereocenter reflecting rapid in vivo epimerization)
#  - VHL VH032 hydroxyproline amide (defined (S,R,S) stereocenters)
CRBN_PIP  = "N5CCN(c6ccc7c(c6)CN(C6CCC(=O)NC6=O)C7=O)CC5"
VHL_AMIDE = "C(=O)N[C@@H](C(C)(C)C)C(=O)N6C[C@H](O)C[C@H]6C(=O)NCc6ccc(-c7scnc7C)cc6"

# Anchored directly onto 160-point Shrake-Rupley SASA-verified solvent-front CCD exit atoms:
#  - Series 1: RLY-2608 (26NH XUZ C38 triazolopyridine C2 exit; 43.9% heterodimer / 70.5% monomer exposed)
RLY_PRE = "N#Cc1c(-c2cc(NC(=O)c3cc(F)cc(C(F)(F)F)c3)c3c(c2)C(=O)N[C@H]3c2cc(F)ccc2Cl)ccc2nc("
RLY_SUF = ")nn12"

#  - Series 2: STX-478 (26OH ZWE N4 2-aminopyrimidine exocyclic NH2; 17.6% in 26OH, 46.4% in 9XW8)
STX_PRE = "Cc1c([C@@H](NC(=O)Nc2cnc(N"
STX_SUF = ")nc2)C(F)(F)F)oc2c(F)cc(F)cc12"

#  - Series 3 (Orthosteric ATP-site controls anchored strictly at the verified solvent-exposed CCD exit atoms):
#      * Inavolisib (8EXV X3N C1 alpha-methyl, 53.7% exposed in 8EXV / 56.4% in 8TGD): L-homoserine O-glycolyl-CRBN
#      * Alpelisib  (4JPS 1LT C6 prolinamide pyrrolidine C3/Cbeta, 65.2% exposed in 4JPS / 65.9% in 7PG6): trans-(2S,3S)-3-oxyprolinamide-VHL
INAVO_C1_PROTAC = f"O=C(COCC[C@H](Nc1ccc2c(c1)OCCn1cc(N3C(=O)OC[C@H]3C(F)F)nc1-2)C(N)=O){CRBN_PIP}"
ALPEL_C6_PROTAC = f"Cc1nc(NC(=O)N2CC[C@H](OCCOC{VHL_AMIDE})[C@H]2C(N)=O)sc1-c1ccnc(C(C)(C)C(F)(F)F)c1"

# Tuple: (name, smiles, series, warhead, e3_ligase, ref_pdb, ref_ccd, p110_ch, p85_ch, expected_exit_atom, design_note)
CANDIDATES = [
    ("Alpelisib (Ref, 4JPS)",  ALPELISIB_SMI,  "Ref Clinical (FDA)",   "Alpelisib (1LT)",   "None",
     None, None, None, None, None,
     "Orthosteric ATP-site clinical reference (WT + mutant p110a)"),
    ("Inavolisib (Ref, 8EXV)", INAVOLISIB_SMI, "Ref Clinical (FDA)",   "Inavolisib (X3N)",  "None",
     None, None, None, None, None,
     "Orthosteric clinical reference with RTK-dependent mutant degradation"),
    ("RLY-2608 (Ref, 26NH)",   RLY2608_SMI,    "Ref Clinical (Ph3)",   "RLY-2608 (XUZ)",    "None",
     None, None, None, None, None,
     "Pan-mutant allosteric reference; open C38 portal (43.9% in 26NH)"),
    ("STX-478 (Ref, 26OH)",    STX478_SMI,     "Ref Clinical (Ph1/2)", "STX-478 (ZWE)",     "None",
     None, None, None, None, None,
     "Compact allosteric reference (MW 401.3); narrow N4 exit (17.6% in 26OH)"),
    ("PIK3CA-PROTAC-1 (RLY-CRBN)",
     RLY_PRE + "COCC(=O)" + CRBN_PIP + RLY_SUF,
     "Series 1 (Allosteric Pan-Mutant)", "RLY-2608 (26NH C38)", "CRBN (Lenalidomide C5)",
     "26NH", "XUZ", "A", "B", "C38",
     "Open C38 portal (43.9%); racemic CRBN glutarimide; amide-capped piperazine (BasN=0)"),
    ("PIK3CA-PROTAC-2 (RLY-VHL)",
     RLY_PRE + "COC" + VHL_AMIDE + RLY_SUF,
     "Series 1 (Allosteric Pan-Mutant)", "RLY-2608 (26NH C38)", "VHL (VH032)",
     "26NH", "XUZ", "A", "B", "C38",
     "Open C38 portal (43.9%); VHL non-IMiD E3 recruiter; BasN=0 aliphatic-amine filter"),
    ("PIK3CA-PROTAC-3 (STX-CRBN)",
     STX_PRE + "CCOCC(=O)" + CRBN_PIP + STX_SUF,
     "Series 2 (Allosteric Compact)", "STX-478 (26OH N4)", "CRBN (Lenalidomide C5)",
     "26OH", "ZWE", "A", "B", "N4",
     "Lowest-MW allosteric CRBN design; N4 aminoethyl-ether-amide (N-alkylated); racemic glutarimide; BasN=0"),
    ("PIK3CA-PROTAC-4 (STX-VHL)",
     STX_PRE + "C(=O)COC" + VHL_AMIDE + STX_SUF,
     "Series 2 (Allosteric Compact)", "STX-478 (26OH N4)", "VHL (VH032)",
     "26OH", "ZWE", "A", "B", "N4",
     "VHL non-IMiD design; N4 amide-glycol-ether (N-acylated); BasN=0 aliphatic-amine filter"),
    ("PIK3CA-PROTAC-5 (Inavo-CRBN)",
     INAVO_C1_PROTAC,
     "Series 3 (Orthosteric Control)", "Inavolisib (8EXV C1)", "CRBN (Lenalidomide C5)",
     "8EXV", "X3N", "A", None, "C1",
     "Orthosteric control at X3N C1 (53.7% in 8EXV / 56.4% in 8TGD); racemic glutarimide; BasN=0"),
    ("PIK3CA-PROTAC-6 (Alpel-VHL)",
     ALPEL_C6_PROTAC,
     "Series 3 (Orthosteric Control)", "Alpelisib (4JPS C6-O)", "VHL (VH032)",
     "4JPS", "1LT", "A", "B", "C6",
     "Orthosteric control at 1LT C6 trans-(2S,3S)-3-oxyprolinamide (65.2% in 4JPS); VHL; BasN=0"),
]

# Rule-based aliphatic basic-amine filter (sp3 N excluding amides, sulfonamides, aryl-bound N, imides, ureas)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")


def in_silico_physchem_tier(mw, clogp, tpsa, series, e3_ligase):
    if "Ref" in series:
        if clogp >= 5.0 or mw > 500:
            return "Lipophilic Ro5-Borderline Reference"
        return "Ro5 Clinical Reference"
    if "Orthosteric" in series:
        if clogp <= 3.5 and mw <= 850:
            return "Low-cLogP bRo5 Orthosteric Control (CRBN)"
        return "Moderate-MW bRo5 Orthosteric Control (VHL)"
    if mw <= 850 and clogp <= 4.2 and tpsa <= 210:
        return "Low-MW bRo5 CRBN Design (BasN=0)"
    if mw <= 960 and "VHL" in e3_ligase:
        return "Moderate-MW bRo5 VHL Design (Non-IMiD)"
    if "VHL" in e3_ligase:
        return "High-MW Lipophilic bRo5 VHL Design (Non-IMiD)"
    return "High-MW Lipophilic bRo5 CRBN Design"


def cif_ligand_graph(pid: str, ccd: str, p110_ch: str, p85_ch: str | None):
    """Build an RDKit heavy-atom connectivity graph from the PDB mmCIF ligand with exact CCD atom names."""
    cif_p = BASE_DIR / ".cache" / "pdb" / f"{pid}.cif"
    _, lig = sasa_mod.parse_cif_complex(cif_p, ccd, p110_ch, p85_ch)
    rw = Chem.RWMol()
    for anm, el, _ in lig:
        atom = Chem.Atom(el.capitalize())
        atom.SetProp("ccd_name", anm)
        rw.AddAtom(atom)
    for i in range(len(lig)):
        for j in range(i + 1, len(lig)):
            d = sasa_mod.dist(lig[i][2], lig[j][2])
            max_b = 1.95 if (lig[i][1] in ("S", "CL", "BR") or lig[j][1] in ("S", "CL", "BR")) else 1.70
            if d < max_b:
                rw.AddBond(i, j, Chem.BondType.SINGLE)
    return rw.GetMol()


def verify_protac_exit_atom(mol, pid: str, ccd: str, p110_ch: str, p85_ch: str | None, expected_exit: str) -> str:
    """Assert that the PROTAC linker attaches strictly at the exact CCD exit atom reported in pik3ca_pdb_sasa_summary.csv."""
    ref_g = cif_ligand_graph(pid, ccd, p110_ch, p85_ch)
    pmol_single = Chem.RWMol(mol)
    for b in pmol_single.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in pmol_single.GetAtoms():
        a.SetIsAromatic(False)
    pmol_single = pmol_single.GetMol()

    matches = pmol_single.GetSubstructMatches(ref_g)
    assert matches, f"CCD heavy-atom graph for {pid}/{ccd} not embedded in PROTAC"
    best_attached = None
    for match in matches:
        mset = set(match)
        attached = set()
        for ref_i, p_i in enumerate(match):
            for nb in pmol_single.GetAtomWithIdx(p_i).GetNeighbors():
                if nb.GetIdx() not in mset:
                    attached.add(ref_g.GetAtomWithIdx(ref_i).GetProp("ccd_name"))
        if best_attached is None or len(attached) < len(best_attached):
            best_attached = attached
    assert best_attached == {expected_exit}, (
        f"Exit-atom mismatch for {pid}/{ccd}: PROTAC attaches at {best_attached}, expected {{{expected_exit}}}"
    )
    return next(iter(best_attached))


def load_unicode_bold_font(size: int):
    for fp in (
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
        "/Library/Fonts/Arial Unicode.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
    ):
        if Path(fp).exists():
            try:
                return ImageFont.truetype(fp, size)
            except Exception:
                continue
    return ImageFont.load_default()


def main():
    # Load verified CCD exit atoms directly from pik3ca_pdb_sasa_summary.csv
    sasa_exit_map = {}
    with open(BASE_DIR / "pik3ca_pdb_sasa_summary.csv") as f:
        for r in csv.DictReader(f):
            sasa_exit_map[(r["pdb_id"], r["ligand_ccd"])] = (r["exit_atom"], float(r["exit_pct_exposed"]))

    core_rly  = Chem.MolFromSmiles("N#Cc1c(-c2cc(NC(=O)c3cc(F)cc(C(F)(F)F)c3)c3c(c2)C(=O)NC3c2cc(F)ccc2Cl)ccc2ncnn12")
    core_stx  = Chem.MolFromSmiles("Cc1c(C(NC(=O)Nc2cnc(N)nc2)C(F)(F)F)oc2c(F)cc(F)cc12")
    core_ina  = Chem.MolFromSmiles("CC(Nc1ccc2c(c1)OCCn1cc(N3C(=O)OCC3C(F)F)nc1-2)C(=O)N")
    core_alp  = Chem.MolFromSmiles("Cc1nc(NC(=O)N2CCCC2C(N)=O)sc1-c1ccnc(C(C)(C)C(F)(F)F)c1")
    core_crbn = Chem.MolFromSmiles("O=C1CCC(N2Cc3cc(N4CCNCC4)ccc3C2=O)C(=O)N1")
    core_vhl  = Chem.MolFromSmiles("CC(C)(C)C(NC=O)C(=O)N1CC(O)CC1C(=O)NCc1ccc(-c2scnc2C)cc1")

    rows, mols, legends = [], [], []
    print(f"{'Candidate':28s} | {'Exit':5s} | {'Formula':19s} | {'MW':7s} | {'cLogP':5s} | {'TPSA':5s} | {'HBD':3s} | {'HBA':3s} | {'Rot':3s} | {'BasN':4s} | {'In-Silico Profile'}")
    for name, smi, ser, wh, e3, ref_pdb, ref_ccd, p110_ch, p85_ch, exp_exit, note in CANDIDATES:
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

        verified_exit = "Ref"
        verified_sasa_pct = ""
        if ref_pdb is not None:
            csv_exit, csv_pct = sasa_exit_map[(ref_pdb, ref_ccd)]
            assert csv_exit == exp_exit, f"CSV exit atom {csv_exit} != expected {exp_exit} for {ref_pdb}/{ref_ccd}"
            verified_exit = verify_protac_exit_atom(mol, ref_pdb, ref_ccd, p110_ch, p85_ch, csv_exit)
            verified_sasa_pct = csv_pct

        can = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        form = rdMolDescriptors.CalcMolFormula(mol)
        mw = round(Descriptors.MolWt(mol), 2)
        lp = round(Crippen.MolLogP(mol), 2)
        tp = round(rdMolDescriptors.CalcTPSA(mol), 1)
        hbd = rdMolDescriptors.CalcNumHBD(mol)
        hba = rdMolDescriptors.CalcNumHBA(mol)
        rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
        bas_n = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
        tier = in_silico_physchem_tier(mw, lp, tp, ser, e3)

        print(f"{name:28s} | {verified_exit:5s} | {form:19s} | {mw:7.2f} | {lp:5.2f} | {tp:5.1f} | {hbd:3d} | {hba:3d} | {rot:3d} | {bas_n:4d} | {tier}")
        rows.append({
            "candidate": name,
            "series": ser,
            "warhead": wh,
            "e3_ligase": e3,
            "verified_ccd_exit_atom": verified_exit,
            "verified_exit_sasa_pct": verified_sasa_pct,
            "canonical_smiles": can,
            "formula": form,
            "mw": mw,
            "clogp": lp,
            "tpsa": tp,
            "hbd": hbd,
            "hba": hba,
            "rot_bonds": rot,
            "basic_amines": bas_n,
            "in_silico_physchem_tier": tier,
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
        try:
            rdCoordGen.AddCoords(m)
        except Exception:
            rdDepictor.Compute2DCoords(m)

    dopts_a = Draw.MolDrawOptions()
    dopts_a.bondLineWidth = 2.0
    dopts_a.legendFontSize = 16
    dopts_a.legendFraction = 0.24
    dopts_a.padding = 0.08
    img_a = Draw.MolsToGridImage(
        mols[:4], molsPerRow=4, subImgSize=(520, 390),
        legends=legends[:4], drawOptions=dopts_a, returnPNG=False,
    )

    dopts_b = Draw.MolDrawOptions()
    dopts_b.bondLineWidth = 2.0
    dopts_b.legendFontSize = 18
    dopts_b.legendFraction = 0.22
    dopts_b.padding = 0.08
    img_b = Draw.MolsToGridImage(
        mols[4:], molsPerRow=2, subImgSize=(1040, 390),
        legends=legends[4:], drawOptions=dopts_b, returnPNG=False,
    )

    banner_h = 52
    gap = 18
    W = max(img_a.width, img_b.width)
    H = banner_h + img_a.height + gap + banner_h + img_b.height + 16
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    font_hdr = load_unicode_bold_font(25)

    draw.rectangle([10, 6, W - 10, banner_h - 4], fill=(241, 245, 249), outline=(203, 213, 225), width=2)
    draw.text((26, 13), "A. RCSB CCD-Verified Clinical PI3Kα Inhibitors (Orthosteric & Mutant-Selective Allosteric)", fill=(15, 23, 42), font=font_hdr)
    canvas.paste(img_a, (0, banner_h))

    y_b = banner_h + img_a.height + gap
    draw.rectangle([10, y_b, W - 10, y_b + banner_h - 10], fill=(239, 246, 255), outline=(147, 197, 253), width=2)
    draw.text((26, y_b + 7), "B. RDKit-Validated PI3Kα PROTACs (Series 1: RLY-2608 C38 | Series 2: STX-478 N4 | Series 3: Orthosteric C1/C6 Controls)", fill=(30, 58, 138), font=font_hdr)
    canvas.paste(img_b, (0, y_b + banner_h - 4))

    canvas.save(str(fig4_p), dpi=(300, 300))
    print(f"\nSaved: {out_csv}")
    print(f"Saved: {fig4_p} ({fig4_p.stat().st_size // 1024} KB, {canvas.width}x{canvas.height})")


if __name__ == "__main__":
    main()
