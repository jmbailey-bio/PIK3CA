"""3D atomic-contact, orthosteric vs. mutant-selective allosteric pocket, and 160-pt Shrake-Rupley SASA audit of human PI3Kalpha (P42336) complexes."""

import csv
import json
import math
import shlex
import urllib.request
from collections import defaultdict
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47, "CL": 1.75, "BR": 1.85}
PROBE = 1.40


def fib_sphere(n: int = 160):
    pts = []
    phi = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        y = 1.0 - (i / float(n - 1)) * 2.0
        r = math.sqrt(max(0.0, 1.0 - y * y))
        th = phi * i
        pts.append((math.cos(th) * r, y, math.sin(th) * r))
    return pts


SPHERE = fib_sphere(160)


def download_cif(pid: str) -> Path:
    p = CACHE_DIR / f"{pid}.cif"
    if not p.exists():
        req = urllib.request.Request(
            f"https://files.rcsb.org/download/{pid}.cif",
            headers={"User-Agent": "jmbailey-bio-pik3ca/1.0"},
        )
        with urllib.request.urlopen(req, timeout=60) as r:
            p.write_bytes(r.read())
    return p


def parse_cif_complex(path: Path, target_comp: str, p110_chain: str, p85_chain: str | None):
    cols = []
    prot = []
    lig = []
    in_atom = False
    lig_inst = None
    allowed_chains = {p110_chain} | ({p85_chain} if p85_chain else set())

    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".")[1])
                in_atom = True
            elif in_atom and (s.startswith("#") or s.startswith("_") or s.startswith("loop_")):
                if prot or lig:
                    break
                in_atom = False
            elif in_atom and s:
                parts = shlex.split(s)
                if len(parts) < len(cols):
                    continue
                r = dict(zip(cols, parts))
                if r.get("label_alt_id", ".") not in (".", "?", "A"):
                    continue
                el = r["type_symbol"].upper()
                if el == "H":
                    continue
                ch = r["auth_asym_id"]
                xyz = (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))
                if r["group_PDB"] == "ATOM" and ch in allowed_chains:
                    try:
                        seq_id = int(r["auth_seq_id"])
                    except ValueError:
                        continue
                    prot.append((ch, r["label_comp_id"], seq_id, r["label_atom_id"], el, xyz))
                elif r["group_PDB"] == "HETATM" and r["label_comp_id"] == target_comp:
                    # Prefer ligand associated with p110_chain (or first instance if separate chain)
                    inst = (ch, r["auth_seq_id"])
                    if lig_inst is None:
                        lig_inst = inst
                    elif lig_inst[0] != p110_chain and ch == p110_chain:
                        lig_inst = inst
                        lig = []
                    if inst == lig_inst:
                        lig.append((r["label_atom_id"], el, xyz))
    return prot, lig


def dist(a, b) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def sasa_atom(xyz, el: str, pool, skip=None) -> float:
    ri = VDW.get(el, 1.70) + PROBE
    tx, ty, tz = xyz
    nbrs = []
    for i, (nxyz, nr) in enumerate(pool):
        if i == skip:
            continue
        dx, dy, dz = nxyz[0] - tx, nxyz[1] - ty, nxyz[2] - tz
        md = ri + nr
        if dx * dx + dy * dy + dz * dz < md * md:
            nbrs.append((nxyz[0], nxyz[1], nxyz[2], nr * nr))
    exp = 0
    for ux, uy, uz in SPHERE:
        px, py, pz = tx + ri * ux, ty + ri * uy, tz + ri * uz
        occ = False
        for nx, ny, nz, nr2 in nbrs:
            if (px - nx) ** 2 + (py - ny) ** 2 + (pz - nz) ** 2 < nr2:
                occ = True
                break
        if not occ:
            exp += 1
    return 4.0 * math.pi * ri * ri * (exp / len(SPHERE))


# Curated 9-entry (10 ligand-site) human PI3Kalpha structural suite:
# (pdb_id, res_A, method, rel_date, complex_desc, pocket_class, lig_ccd, p110_chain, p85_chain, exit_atom, exit_moiety)
STRUCTURES = [
    ("4JPS", 2.20, "X-ray",   "2014-04-02", "WT p110a/p85a + Alpelisib (1LT)",              "Orthosteric", "1LT", "A", "B",  "C6",  "Prolinamide pyrrolidine C4 (C6)"),
    ("7PG6", 2.50, "X-ray",   "2022-08-24", "WT p110a/p85a + Alpelisib (1LT)",              "Orthosteric", "1LT", "A", "B",  "C6",  "Prolinamide pyrrolidine C4 (C6)"),
    ("8EXV", 2.48, "X-ray",   "2022-11-30", "WT p110a + Inavolisib (X3N)",                  "Orthosteric", "X3N", "A", None, "C1",  "L-Alaninamide alpha-Me/amide (C1)"),
    ("26NH", 2.65, "Cryo-EM", "2026-12-02", "R88Q p110a/p85a + RLY-2608 (XUZ)",             "Allosteric",  "XUZ", "A", "B",  "C38", "Triazolopyridine C2 portal (C38)"),
    ("9XW2", 2.89, "Cryo-EM", "2026-11-18", "E542K p110a + RLY-2608 (XUZ)",                 "Allosteric",  "XUZ", "B", None, "C38", "Triazolopyridine C2 portal (C38)"),
    ("9XVY", 3.01, "Cryo-EM", "2026-11-18", "E545K p110a + RLY-2608 (XUZ)",                 "Allosteric",  "XUZ", "A", None, "C38", "Triazolopyridine C2 portal (C38)"),
    ("26OH", 2.80, "Cryo-EM", "2026-12-02", "R88Q p110a/p85a + STX-478 (ZWE)",              "Allosteric",  "ZWE", "A", "B",  "N4",  "2-Aminopyrimidine exocyclic NH2 (N4)"),
    ("9XW8", 2.86, "Cryo-EM", "2026-09-23", "E542K p110a + STX-478 (ZWE)",                  "Allosteric",  "ZWE", "A", None, "N4",  "2-Aminopyrimidine exocyclic NH2 (N4)"),
    ("8TGD", 2.93, "X-ray",   "2023-09-06", "H1047R p110a/p85a + STX-478 (ZWE; ternary)",   "Allosteric",  "ZWE", "A", "B",  "N4",  "2-Aminopyrimidine exocyclic NH2 (N4)"),
    ("8TGD", 2.93, "X-ray",   "2023-09-06", "H1047R p110a/p85a + Inavolisib (X3N; ternary)","Orthosteric", "X3N", "A", "B",  "C1",  "L-Alaninamide alpha-Me/amide (C1)"),
    ("9XW5", 3.31, "Cryo-EM", "2026-09-23", "H1047R p110a/p85a + STX-478 (ZWE)",            "Allosteric",  "ZWE", "A", "B",  "N4",  "2-Aminopyrimidine exocyclic NH2 (N4)"),
]

# Key p110alpha (UniProt P42336) pocket & resistance landmarks:
# Orthosteric: K802 (catalytic), V851 (hinge), Q859 (PI3Kalpha isoform selectivity)
# Allosteric cryptic pocket: L911, F937, D1018, H1047/R1047 (hotspot), W1057 (C-tail)
KEY_RES = [
    (802, "K802"),
    (851, "V851"),
    (859, "Q859"),
    (911, "L911"),
    (937, "F937"),
    (1018, "D1018"),
    (1047, "H1047"),
    (1057, "W1057"),
]


def main():
    summary_rows = []
    lysine_json = {}

    for pid, res_a, method, rel_dt, desc, pclass, ccd, p110_ch, p85_ch, exit_nm, exit_desc in STRUCTURES:
        cif_p = download_cif(pid)
        prot, lig = parse_cif_complex(cif_p, ccd, p110_ch, p85_ch)
        assert lig, f"Ligand {ccd} not found in {pid}"

        comp_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, _, _, _, e, x in prot] + [
            (x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig
        ]
        lig_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig]
        n_prot = len(prot)

        # Verify canonical residue identities on p110alpha chain
        p110_atoms = [a for a in prot if a[0] == p110_ch]
        res_dists = {}
        for rnum, rlbl in KEY_RES:
            ra = [a for a in p110_atoms if a[2] == rnum]
            res_dists[rlbl] = round(min(dist(la[2], r[5]) for la in lig for r in ra), 2) if ra else ""

        # Compute SASA of all ligand heavy atoms & locate chosen exit atom
        lig_sasa_map = {}
        for i, (anm, el, xyz) in enumerate(lig):
            sc = sasa_atom(xyz, el, comp_pool, n_prot + i)
            sf = sasa_atom(xyz, el, lig_pool, i)
            lig_sasa_map[anm] = (sc, sf, 100.0 * sc / sf if sf > 0 else 0.0)
        tot_lig_sc = sum(v[0] for v in lig_sasa_map.values())
        tot_lig_sf = sum(v[1] for v in lig_sasa_map.values())

        ex_idx = [i for i, a in enumerate(lig) if a[0] == exit_nm][0]
        ex_atom = lig[ex_idx]
        ex_sc, ex_sf, ex_pct = lig_sasa_map[exit_nm]

        # Exposed surface lysines (SC SASA >= 40 A^2) within 30 A across BOTH p110alpha and p85alpha!
        lys_by = defaultdict(list)
        for idx, a in enumerate(prot):
            if a[1] == "LYS":
                lys_by[(a[0], a[2])].append((idx, a))

        lys_p110, lys_p85 = [], []
        for (ch, rnum), items in lys_by.items():
            nz = [a for _, a in items if a[3] == "NZ"]
            if not nz:
                continue
            dex = dist(ex_atom[2], nz[0][5])
            if dex > 30.0:
                continue
            sc_s = nz_s = 0.0
            for idx, a in items:
                if a[3] in ("N", "CA", "C", "O"):
                    continue
                area = sasa_atom(a[5], a[4], comp_pool, idx)
                sc_s += area
                if a[3] == "NZ":
                    nz_s = area
            if sc_s >= 40.0:
                sub = "p110a" if ch == p110_ch else "p85a"
                rec = {
                    "subunit": sub,
                    "chain": ch,
                    "res_num": rnum,
                    "label": f"{sub}:K{rnum}",
                    "dist_A": round(dex, 1),
                    "sc_sasa_A2": round(sc_s, 1),
                    "nz_sasa_A2": round(nz_s, 1),
                }
                if sub == "p110a":
                    lys_p110.append(rec)
                else:
                    lys_p85.append(rec)

        lys_p110.sort(key=lambda x: x["dist_A"])
        lys_p85.sort(key=lambda x: x["dist_A"])
        lys_all = sorted(lys_p110 + lys_p85, key=lambda x: x["dist_A"])

        top3_p110 = "; ".join(f"K{x['res_num']}({x['dist_A']}A,{x['sc_sasa_A2']}A2)" for x in lys_p110[:3])
        top2_p85 = "; ".join(f"p85:K{x['res_num']}({x['dist_A']}A,{x['sc_sasa_A2']}A2)" for x in lys_p85[:2]) if lys_p85 else "none"

        key_id = f"{pid}_{ccd}"
        lysine_json[key_id] = {
            "pdb_id": pid,
            "complex": desc,
            "pocket_class": pclass,
            "ligand_ccd": ccd,
            "exit_atom": exit_nm,
            "exit_sasa_complex": round(ex_sc, 2),
            "exit_pct_exposed": round(ex_pct, 1),
            "lysines": lys_all,
        }

        print(
            f"{pid:4s}({ccd}) | {pclass:11s} | V851={str(res_dists['V851']):5s} Q859={str(res_dists['Q859']):5s} "
            f"L911={str(res_dists['L911']):5s} F937={str(res_dists['F937']):5s} H1047={str(res_dists['H1047']):5s} | "
            f"Exit {exit_nm}={ex_sc:4.1f}/{ex_sf:4.1f} ({ex_pct:4.1f}%) Tot={100*tot_lig_sc/tot_lig_sf:4.1f}% | "
            f"nK(a/b)={len(lys_p110)}/{len(lys_p85)} | {top3_p110}"
        )

        summary_rows.append({
            "pdb_id": pid,
            "resolution_A": res_a,
            "method": method,
            "release_date": rel_dt,
            "complex": desc,
            "pocket_class": pclass,
            "ligand_ccd": ccd,
            "dist_K802": res_dists["K802"],
            "dist_V851": res_dists["V851"],
            "dist_Q859": res_dists["Q859"],
            "dist_L911": res_dists["L911"],
            "dist_F937": res_dists["F937"],
            "dist_D1018": res_dists["D1018"],
            "dist_H1047": res_dists["H1047"],
            "dist_W1057": res_dists["W1057"],
            "exit_atom": exit_nm,
            "exit_moiety": exit_desc,
            "exit_sasa_complex": round(ex_sc, 2),
            "exit_sasa_free": round(ex_sf, 2),
            "exit_pct_exposed": round(ex_pct, 1),
            "ligand_total_sasa_pct": round(100.0 * tot_lig_sc / tot_lig_sf, 1),
            "n_lys_p110a_30A": len(lys_p110),
            "n_lys_p85a_30A": len(lys_p85),
            "top3_p110a_lysines": top3_p110,
            "top2_p85a_lysines": top2_p85,
        })

    out_csv = BASE_DIR / "pik3ca_pdb_sasa_summary.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)
    (CACHE_DIR / "lysine_details.json").write_text(json.dumps(lysine_json, indent=2), encoding="utf-8")
    print(f"\nSaved {len(summary_rows)} rows to {out_csv}")


if __name__ == "__main__":
    main()
