"""Reproducible Broad DepMap CRISPR essentiality co-dependency audit for PIK3CA via Open Targets GraphQL v4."""

import csv
import json
import math
import statistics
import urllib.request
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# Verified Ensembl IDs via Open Targets Platform GraphQL v4
GENES = {
    "PIK3CA": "ENSG00000121879",
    "PIK3R1": "ENSG00000145675",
    "AKT1":   "ENSG00000142208",
    "MTOR":   "ENSG00000198793",
    "RPTOR":  "ENSG00000141564",
    "ESR1":   "ENSG00000091831",
    "FOXA1":  "ENSG00000129514",
    "GATA3":  "ENSG00000107485",
    "CCND1":  "ENSG00000110092",
    "CDK4":   "ENSG00000135446",
    "CDK6":   "ENSG00000105810",
    "ERBB2":  "ENSG00000141736",
    "ERBB3":  "ENSG00000065361",
    "IGF1R":  "ENSG00000140443",
    "INSR":   "ENSG00000171105",
    "PTEN":   "ENSG00000171862",
    "NF1":    "ENSG00000196712",
    "MYC":    "ENSG00000136997",
    "BCL2":   "ENSG00000171791",
    "MCL1":   "ENSG00000143384",
    "KAT6A":  "ENSG00000083168",
    "PIM1":   "ENSG00000137193",
    "SGK1":   "ENSG00000118515",
}

QUERY = """
query($id: String!) {
  target(ensemblId: $id) {
    approvedSymbol
    depMapEssentiality {
      tissueName
      screens {
        depmapId
        cellLineName
        diseaseFromSource
        geneEffect
      }
    }
  }
}
"""


def ot_query(sym: str, ensg: str):
    cache_p = CACHE_DIR / f"{sym}_{ensg}.json"
    if cache_p.exists():
        return json.loads(cache_p.read_text(encoding="utf-8"))
    payload = json.dumps({"query": QUERY, "variables": {"id": ensg}}).encode()
    req = urllib.request.Request(
        "https://api.platform.opentargets.org/api/v4/graphql",
        data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "jmbailey-bio-pik3ca/1.0"},
    )
    with urllib.request.urlopen(req, timeout=30) as r:
        data = json.loads(r.read().decode())["data"]["target"]["depMapEssentiality"] or []
    cache_p.write_text(json.dumps(data), encoding="utf-8")
    return data


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return 0.0
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return num / den if den else 0.0


def main():
    gene_scores, cell_meta = {}, {}
    for sym, ensg in GENES.items():
        smap = {}
        for t in ot_query(sym, ensg):
            tname = t.get("tissueName") or ""
            for sc in t.get("screens") or []:
                ge = sc.get("geneEffect")
                if ge is None:
                    continue
                cid = sc["depmapId"]
                smap[cid] = float(ge)
                if cid not in cell_meta:
                    cell_meta[cid] = (
                        sc.get("cellLineName") or "",
                        tname,
                        sc.get("diseaseFromSource") or "",
                    )
        gene_scores[sym] = smap

    pik = gene_scores["PIK3CA"]
    pik_dep = [c for c, v in pik.items() if v < -0.5]
    breast_lines = [
        c for c in pik
        if "breast" in cell_meta[c][1].lower() or "breast" in cell_meta[c][2].lower()
    ]
    breast_dep = [c for c in breast_lines if pik[c] < -0.5]

    print(f"Total DepMap lines with PIK3CA score: {len(pik)}")
    print(f"Pan-cancer PIK3CA-dependent (geneEffect < -0.5): {len(pik_dep)}")
    print(f"Total breast cancer lines: {len(breast_lines)}")
    print(f"Breast PIK3CA-dependent (geneEffect < -0.5): {len(breast_dep)}")

    # Show top breast PIK3CA-dependent lines
    top_breast = sorted(breast_dep, key=lambda c: pik[c])
    print("\nTop breast PIK3CA-dependent lines:")
    for c in top_breast[:15]:
        nm, tis, dis = cell_meta[c]
        esr1 = gene_scores["ESR1"].get(c, float("nan"))
        erbb2 = gene_scores["ERBB2"].get(c, float("nan"))
        akt1 = gene_scores["AKT1"].get(c, float("nan"))
        ccnd1 = gene_scores["CCND1"].get(c, float("nan"))
        print(f"  {nm:12s} ({c}) | PIK3CA={pik[c]:+.3f} | ESR1={esr1:+.3f} | ERBB2={erbb2:+.3f} | AKT1={akt1:+.3f} | CCND1={ccnd1:+.3f} | {dis}")

    # Save breast cell line detail table to .cache for plotting / reference
    breast_detail = []
    for c in top_breast:
        nm, tis, dis = cell_meta[c]
        rec = {"depmapId": c, "cellLineName": nm, "tissueName": tis, "diseaseFromSource": dis}
        for sym in GENES:
            rec[sym] = round(gene_scores[sym][c], 4) if c in gene_scores[sym] else ""
        breast_detail.append(rec)
    (CACHE_DIR / "breast_pik3ca_dep_lines.json").write_text(json.dumps(breast_detail, indent=2), encoding="utf-8")

    rows = []
    print(f"\n{'Gene':8s} | {'AllDep%':7s} {'AllMed':7s} | {'BrDep%':7s} {'BrMed':7s} | {'r_Pan':7s} {'r_Breast':8s}")
    for sym in GENES:
        sm = gene_scores[sym]
        va = [sm[c] for c in pik_dep if c in sm]
        vb = [sm[c] for c in breast_dep if c in sm]
        common_all = [c for c in pik if c in sm]
        common_br = [c for c in breast_lines if c in sm]
        r_all = pearson([pik[c] for c in common_all], [sm[c] for c in common_all])
        r_br = pearson([pik[c] for c in common_br], [sm[c] for c in common_br])
        row = {
            "gene": sym,
            "all_pik3ca_dep_n": len(va),
            "all_pik3ca_dep_pct": round(100.0 * sum(v < -0.5 for v in va) / len(va), 1) if va else 0.0,
            "all_pik3ca_dep_median": round(statistics.median(va), 4) if va else 0.0,
            "breast_pik3ca_dep_n": len(vb),
            "breast_pik3ca_dep_pct": round(100.0 * sum(v < -0.5 for v in vb) / len(vb), 1) if vb else 0.0,
            "breast_pik3ca_dep_median": round(statistics.median(vb), 4) if vb else 0.0,
            "pearson_r_with_PIK3CA_pancancer": round(r_all, 4),
            "pearson_r_with_PIK3CA_breast": round(r_br, 4),
        }
        rows.append(row)
        print(
            f"{sym:8s} | {row['all_pik3ca_dep_pct']:6.1f}% {row['all_pik3ca_dep_median']:+7.3f} | "
            f"{row['breast_pik3ca_dep_pct']:6.1f}% {row['breast_pik3ca_dep_median']:+7.3f} | "
            f"{row['pearson_r_with_PIK3CA_pancancer']:+7.3f} {row['pearson_r_with_PIK3CA_breast']:+8.3f}"
        )

    out_csv = BASE_DIR / "depmap_pik3ca_codependencies.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved {len(rows)} gene rows to {out_csv}")


if __name__ == "__main__":
    main()
