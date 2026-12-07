"""Global, breast-cancer-stratified, real-world DDI, case-level, and FDA-label OpenFDA FAERS audit for PI3Kalpha/AKT inhibitors."""

import csv
import json
import math
import statistics
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime
from pathlib import Path

from scipy.stats import fisher_exact

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

API_EVENT = "https://api.fda.gov/drug/event.json"
API_LABEL = "https://api.fda.gov/drug/label.json"

DRUGS = [
    ("inavolisib",   'patient.drug.openfda.generic_name:"inavolisib"'),
    ("alpelisib",    'patient.drug.openfda.generic_name:"alpelisib"'),
    ("capivasertib", 'patient.drug.openfda.generic_name:"capivasertib"'),
    ("everolimus",   'patient.drug.openfda.generic_name:"everolimus"'),
    ("palbociclib",  'patient.drug.openfda.generic_name:"palbociclib"'),
    ("fulvestrant",  'patient.drug.openfda.generic_name:"fulvestrant"'),
]

AE_CLUSTERS = {
    "Hyperglycemia": [
        "HYPERGLYCAEMIA",
        "BLOOD GLUCOSE INCREASED",
        "DIABETES MELLITUS",
        "TYPE 2 DIABETES MELLITUS",
        "GLYCOSYLATED HAEMOGLOBIN INCREASED",
        "HYPERGLYCAEMIC CRISIS",
    ],
    "Diabetic_Ketoacidosis": [
        "DIABETIC KETOACIDOSIS",
        "EUGLYCAEMIC DIABETIC KETOACIDOSIS",
        "KETOACIDOSIS",
        "DIABETIC HYPEROSMOLAR COMA",
        "HYPERGLYCAEMIC HYPEROSMOLAR NONKETOTIC SYNDROME",
    ],
    "Stomatitis_Mucositis": [
        "STOMATITIS",
        "MUCOSAL INFLAMMATION",
        "MOUTH ULCERATION",
        "APHTHOUS ULCER",
    ],
    "Severe_Rash_SCAR": [
        "RASH",
        "RASH MACULO-PAPULAR",
        "RASH PRURITIC",
        "RASH ERYTHEMATOUS",
        "STEVENS-JOHNSON SYNDROME",
        "TOXIC EPIDERMAL NECROLYSIS",
        "DRUG REACTION WITH EOSINOPHILIA AND SYSTEMIC SYMPTOMS",
        "ERYTHEMA MULTIFORME",
    ],
    "SCAR_Only": [
        "STEVENS-JOHNSON SYNDROME",
        "TOXIC EPIDERMAL NECROLYSIS",
        "DRUG REACTION WITH EOSINOPHILIA AND SYSTEMIC SYMPTOMS",
        "ERYTHEMA MULTIFORME",
    ],
    "Diarrhea_Colitis": [
        "DIARRHOEA",
        "COLITIS",
        "ENTEROCOLITIS",
        "DEHYDRATION",
    ],
    "Neutropenia_FN": [
        "NEUTROPENIA",
        "FEBRILE NEUTROPENIA",
        "NEUTROPHIL COUNT DECREASED",
        "AGRANULOCYTOSIS",
    ],
}

BC_IND = (
    'patient.drug.drugindication:"breast cancer" OR '
    'patient.drug.drugindication:"breast neoplasm" OR '
    'patient.drug.drugindication:"metastatic breast" OR '
    'patient.drug.drugindication:"invasive ductal" OR '
    'patient.drug.drugindication:"hormone receptor"'
)

SGLT2_Q = (
    'patient.drug.openfda.generic_name:"empagliflozin" OR '
    'patient.drug.openfda.generic_name:"dapagliflozin" OR '
    'patient.drug.openfda.generic_name:"canagliflozin" OR '
    'patient.drug.openfda.generic_name:"ertugliflozin"'
)
METFORMIN_Q = 'patient.drug.openfda.generic_name:"metformin"'
STEROID_Q = (
    'patient.drug.openfda.generic_name:"dexamethasone" OR '
    'patient.drug.openfda.generic_name:"prednisone" OR '
    'patient.drug.openfda.generic_name:"methylprednisolone" OR '
    'patient.drug.openfda.generic_name:"prednisolone"'
)
ANTIHIST_Q = (
    'patient.drug.openfda.generic_name:"cetirizine" OR '
    'patient.drug.openfda.generic_name:"loratadine" OR '
    'patient.drug.openfda.generic_name:"fexofenadine"'
)


def fetch_json(url: str, retries: int = 4):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-pik3ca/1.0"})
            with urllib.request.urlopen(req, timeout=25) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return {"meta": {"results": {"total": 0}}, "results": []}
            time.sleep(0.6 * (attempt + 1))
        except Exception:
            time.sleep(0.6 * (attempt + 1))
    return {"meta": {"results": {"total": 0}}, "results": []}


def faers_count(search_q: str) -> int:
    url = f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=1"
    d = fetch_json(url)
    time.sleep(0.16)
    return int(d.get("meta", {}).get("results", {}).get("total", 0))


def ae_expr(terms):
    return " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{t}"' for t in terms)


def stats_2x2(a, n_drug, n_ae, n_tot):
    b = max(0, n_drug - a)
    c = max(0, n_ae - a)
    d = max(0, n_tot - a - b - c)
    pct = 100.0 * a / n_drug if n_drug else 0.0
    if a == 0:
        return pct, None, None, None, None, None
    if b == 0 or c == 0 or d == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.96 * se)
    hi = math.exp(math.log(ror) + 1.96 * se)
    prr = (a / n_drug) / (c / (c + d)) if (n_drug and (c + d) and c) else 0.0
    e_val = (n_drug * n_ae) / n_tot if n_tot else 0.0
    ic = math.log2((a + 0.5) / (e_val + 0.5))
    ic025 = ic - 3.3 * (a + 0.5) ** (-0.5) - 2.0 * (a + 0.5) ** (-1.5)
    return pct, ror, lo, hi, prr, ic025


def run_cohort(cohort_name: str, base_filter: str):
    n_tot = faers_count(base_filter) if base_filter else faers_count("_exists_:safetyreportid")
    print(f"\n=== {cohort_name} (N = {n_tot:,}) ===")
    ae_totals = {}
    for ae_name, terms in AE_CLUSTERS.items():
        q = f"({base_filter}) AND ({ae_expr(terms)})" if base_filter else f"({ae_expr(terms)})"
        ae_totals[ae_name] = faers_count(q)

    rows = []
    for dname, dq in DRUGS:
        ps_q = f"({dq} AND patient.drug.drugcharacterization:1)"
        full_d = f"({base_filter}) AND {ps_q}" if base_filter else ps_q
        n_drug = faers_count(full_d)
        for ae_name, terms in AE_CLUSTERS.items():
            a = faers_count(f"{full_d} AND ({ae_expr(terms)})") if n_drug else 0
            pct, ror, lo, hi, prr, ic025 = stats_2x2(a, n_drug, ae_totals[ae_name], n_tot)
            sig = "STRONG" if (a >= 3 and lo is not None and lo > 1.0 and prr >= 2.0 and ic025 > 0) else (
                "SIGNAL" if (a >= 3 and lo is not None and lo > 1.0) else "NONE"
            )
            rstr = f"{ror:.2f} ({lo:.2f}-{hi:.2f})" if ror is not None else "n/a"
            icstr = f"{ic025:+.2f}" if ic025 is not None else "n/a"
            print(f"  {dname:13s} | {ae_name:22s} | a={a:5d}/{n_drug:6d} ({pct:5.2f}%) | ROR={rstr:20s} | IC025={icstr:6s} | {sig}")
            rows.append({
                "section": "disproportionality",
                "cohort": cohort_name,
                "drug": dname,
                "comparator": "",
                "ae": ae_name,
                "a": a,
                "n_drug": n_drug,
                "n_ae_or_comp_a": ae_totals[ae_name],
                "n_cohort_or_comp_n": n_tot,
                "pct": round(pct, 3),
                "comp_pct": "",
                "ror_or_or": round(ror, 3) if ror is not None else "",
                "ci_lo": round(lo, 3) if lo is not None else "",
                "ci_hi": round(hi, 3) if hi is not None else "",
                "prr": round(prr, 3) if prr is not None else "",
                "ic025": round(ic025, 3) if ic025 is not None else "",
                "fisher_p": "",
                "signal": sig,
            })
    return rows


def fisher_ddi(label: str, comp_label: str, ae_name: str, q_exp: str, q_ref: str):
    ae_q = ae_expr(AE_CLUSTERS[ae_name])
    n1 = faers_count(q_exp)
    a1 = faers_count(f"({q_exp}) AND ({ae_q})") if n1 else 0
    n2 = faers_count(q_ref)
    a2 = faers_count(f"({q_ref}) AND ({ae_q})") if n2 else 0
    b1, b2 = max(0, n1 - a1), max(0, n2 - a2)
    pct1 = 100.0 * a1 / n1 if n1 else 0.0
    pct2 = 100.0 * a2 / n2 if n2 else 0.0
    if n1 == 0 or n2 == 0:
        orr, pval = None, None
        lo, hi = None, None
    else:
        orr, pval = fisher_exact([[a1, b1], [a2, b2]], alternative="two-sided")
        if a1 > 0 and b1 > 0 and a2 > 0 and b2 > 0:
            se = math.sqrt(1.0 / a1 + 1.0 / b1 + 1.0 / a2 + 1.0 / b2)
            lo = math.exp(math.log(orr) - 1.96 * se)
            hi = math.exp(math.log(orr) + 1.96 * se)
        else:
            aa, bb, cc, dd = a1 + 0.5, b1 + 0.5, a2 + 0.5, b2 + 0.5
            r_adj = (aa * dd) / (bb * cc)
            se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
            lo = math.exp(math.log(r_adj) - 1.96 * se)
            hi = math.exp(math.log(r_adj) + 1.96 * se)
    sig = "SIGNIFICANT" if (pval is not None and pval < 0.05) else "NS"
    or_s = f"{orr:.2f}" if (orr is not None and math.isfinite(orr)) else "inf"
    p_s = f"{pval:.3e}" if pval is not None else "n/a"
    print(f"  DDI {label:32s} vs {comp_label:24s} | {ae_name:21s} | {a1}/{n1} ({pct1:5.2f}%) vs {a2}/{n2} ({pct2:5.2f}%) | OR={or_s} p={p_s}")
    return {
        "section": "ddi_fisher",
        "cohort": "RealWorld_AnyRole",
        "drug": label,
        "comparator": comp_label,
        "ae": ae_name,
        "a": a1,
        "n_drug": n1,
        "n_ae_or_comp_a": a2,
        "n_cohort_or_comp_n": n2,
        "pct": round(pct1, 3),
        "comp_pct": round(pct2, 3),
        "ror_or_or": round(orr, 3) if (orr is not None and math.isfinite(orr)) else ("inf" if orr is not None else ""),
        "ci_lo": round(lo, 3) if lo is not None else "",
        "ci_hi": round(hi, 3) if hi is not None else "",
        "prr": "",
        "ic025": "",
        "fisher_p": f"{pval:.4e}" if pval is not None else "",
        "signal": sig,
    }


def parse_yyyymmdd(s):
    if not s or len(str(s)) < 8:
        return None
    try:
        return datetime.strptime(str(s)[:8], "%Y%m%d")
    except Exception:
        return None


def audit_case_level(drug_name: str, drug_q: str, ae_name: str, max_pages: int = 5):
    """Deduplicate safetyreportid records and compute fatality, hospitalization, and onset/duration days."""
    ae_q = ae_expr(AE_CLUSTERS[ae_name])
    q = f"({drug_q} AND patient.drug.drugcharacterization:1) AND ({ae_q})"
    seen = {}
    total_reported = 0
    for page in range(max_pages):
        skip = page * 100
        url = f"{API_EVENT}?search={urllib.parse.quote(q)}&limit=100&skip={skip}"
        d = fetch_json(url)
        time.sleep(0.18)
        total_reported = int(d.get("meta", {}).get("results", {}).get("total", 0))
        res = d.get("results", [])
        if not res:
            break
        for rec in res:
            rid = rec.get("safetyreportid")
            if not rid:
                continue
            ver = int(rec.get("safetyreportversion") or 0)
            if rid not in seen or ver > seen[rid]["ver"]:
                death = str(rec.get("seriousnessdeath") or "0") == "1"
                hosp = str(rec.get("seriousnesshospitalization") or "0") == "1"
                lt = str(rec.get("seriousnesslifethreatening") or "0") == "1"
                # Compute duration from target drug start date to stop date or receipt date
                onset_days = None
                rec_dt = parse_yyyymmdd(rec.get("receiptdate"))
                for dr in rec.get("patient", {}).get("drug", []):
                    gn = " ".join(dr.get("openfda", {}).get("generic_name", [])).lower()
                    mp = (dr.get("medicinalproduct") or "").lower()
                    if drug_name in gn or drug_name in mp:
                        st = parse_yyyymmdd(dr.get("drugstartdate"))
                        en = parse_yyyymmdd(dr.get("drugenddate")) or rec_dt
                        if st and en and 0 <= (en - st).days <= 1825:
                            onset_days = (en - st).days
                            break
                seen[rid] = {"ver": ver, "death": death, "hosp": hosp, "lt": lt, "days": onset_days}
        if skip + 100 >= total_reported:
            break

    n_uniq = len(seen)
    n_death = sum(v["death"] for v in seen.values())
    n_hosp = sum(v["hosp"] for v in seen.values())
    n_lt = sum(v["lt"] for v in seen.values())
    days_list = [v["days"] for v in seen.values() if v["days"] is not None]
    med_d = round(statistics.median(days_list), 1) if days_list else None
    iqr_lo = round(statistics.quantiles(days_list, n=4)[0], 1) if len(days_list) >= 4 else None
    iqr_hi = round(statistics.quantiles(days_list, n=4)[2], 1) if len(days_list) >= 4 else None
    summary = {
        "drug": drug_name,
        "ae": ae_name,
        "api_total": total_reported,
        "sampled_unique_ids": n_uniq,
        "fatal_n": n_death,
        "fatal_pct": round(100.0 * n_death / n_uniq, 1) if n_uniq else 0.0,
        "hosp_n": n_hosp,
        "hosp_pct": round(100.0 * n_hosp / n_uniq, 1) if n_uniq else 0.0,
        "lifethreat_n": n_lt,
        "lifethreat_pct": round(100.0 * n_lt / n_uniq, 1) if n_uniq else 0.0,
        "duration_n": len(days_list),
        "median_days": med_d,
        "iqr_days": f"{iqr_lo}-{iqr_hi}" if iqr_lo is not None else "",
    }
    print(
        f"  CASE {drug_name:12s} | {ae_name:22s} | uniq={n_uniq:4d}/{total_reported:4d} | "
        f"fatal={n_death} ({summary['fatal_pct']}%) | hosp={n_hosp} ({summary['hosp_pct']}%) | "
        f"med_days={med_d} (n={len(days_list)})"
    )
    return summary


def fetch_fda_labels():
    labels = {}
    for brand, generic in [("ITOVEBI", "inavolisib"), ("PIQRAY", "alpelisib"), ("TRUQAP", "capivasertib")]:
        q = f'openfda.brand_name:"{brand}"'
        url = f"{API_LABEL}?search={urllib.parse.quote(q)}&limit=1"
        d = fetch_json(url)
        time.sleep(0.2)
        res = d.get("results", [])
        if not res:
            q2 = f'openfda.generic_name:"{generic}"'
            d = fetch_json(f"{API_LABEL}?search={urllib.parse.quote(q2)}&limit=1")
            res = d.get("results", [])
        if res:
            rec = res[0]
            labels[brand] = {
                "effective_time": rec.get("effective_time", ""),
                "boxed_warning": (rec.get("boxed_warning") or [""])[0][:1200],
                "indications": (rec.get("indications_and_usage") or [""])[0][:1200],
                "dosage_sec2": (rec.get("dosage_and_administration") or [""])[0][:2000],
                "warnings_sec5": (rec.get("warnings_and_cautions") or rec.get("warnings") or [""])[0][:3500],
                "ddi_sec7": (rec.get("drug_interactions") or [""])[0][:2500],
            }
            print(f"  LABEL {brand:8s} | effective={labels[brand]['effective_time']} | sec5_len={len(labels[brand]['warnings_sec5'])} | sec7_len={len(labels[brand]['ddi_sec7'])}")
        else:
            print(f"  LABEL {brand:8s} | NOT FOUND")
    (CACHE_DIR / "fda_labels_excerpt.json").write_text(json.dumps(labels, indent=2), encoding="utf-8")
    return labels


def main():
    all_rows = []
    # 1. Global & Breast-Cancer-Stratified Disproportionality
    all_rows.extend(run_cohort("Global_FAERS", ""))
    all_rows.extend(run_cohort("BreastCancer_Only", BC_IND))

    # 2. Real-World Co-Administration DDIs (any drug role)
    print("\n=== REAL-WORLD CO-ADMINISTRATION DDI FISHER EXACT TESTS ===")
    dmap = dict(DRUGS)
    pi3k_any = f'({dmap["alpelisib"]} OR {dmap["inavolisib"]} OR {dmap["capivasertib"]})'
    pi3k_alpha_any = f'({dmap["alpelisib"]} OR {dmap["inavolisib"]})'

    # (a) SGLT2i vs Metformin-only -> DKA
    ddi_specs = [
        ("PI3K/AKT+SGLT2i", "PI3K/AKT+Metformin_Only", "Diabetic_Ketoacidosis",
         f"{pi3k_any} AND ({SGLT2_Q})",
         f"{pi3k_any} AND ({METFORMIN_Q}) AND NOT ({SGLT2_Q})"),
        ("Alpelisib+SGLT2i", "Alpelisib+Metformin_Only", "Diabetic_Ketoacidosis",
         f"{dmap['alpelisib']} AND ({SGLT2_Q})",
         f"{dmap['alpelisib']} AND ({METFORMIN_Q}) AND NOT ({SGLT2_Q})"),
        ("Inavolisib+SGLT2i", "Inavolisib+Metformin_Only", "Diabetic_Ketoacidosis",
         f"{dmap['inavolisib']} AND ({SGLT2_Q})",
         f"{dmap['inavolisib']} AND ({METFORMIN_Q}) AND NOT ({SGLT2_Q})"),
        ("Capivasertib+SGLT2i", "Capivasertib+Metformin_Only", "Diabetic_Ketoacidosis",
         f"{dmap['capivasertib']} AND ({SGLT2_Q})",
         f"{dmap['capivasertib']} AND ({METFORMIN_Q}) AND NOT ({SGLT2_Q})"),
        ("Alpelisib+SGLT2i", "Alpelisib_No_SGLT2i", "Diabetic_Ketoacidosis",
         f"{dmap['alpelisib']} AND ({SGLT2_Q})",
         f"{dmap['alpelisib']} AND NOT ({SGLT2_Q})"),
        # (b) Systemic corticosteroids -> Hyperglycemia & DKA
        ("PI3Ka+Steroids", "PI3Ka_No_Steroids", "Hyperglycemia",
         f"{pi3k_alpha_any} AND ({STEROID_Q})",
         f"{pi3k_alpha_any} AND NOT ({STEROID_Q})"),
        ("PI3Ka+Steroids", "PI3Ka_No_Steroids", "Diabetic_Ketoacidosis",
         f"{pi3k_alpha_any} AND ({STEROID_Q})",
         f"{pi3k_alpha_any} AND NOT ({STEROID_Q})"),
        ("Alpelisib+Steroids", "Alpelisib_No_Steroids", "Diabetic_Ketoacidosis",
         f"{dmap['alpelisib']} AND ({STEROID_Q})",
         f"{dmap['alpelisib']} AND NOT ({STEROID_Q})"),
        ("Inavolisib+Steroids", "Inavolisib_No_Steroids", "Hyperglycemia",
         f"{dmap['inavolisib']} AND ({STEROID_Q})",
         f"{dmap['inavolisib']} AND NOT ({STEROID_Q})"),
        # (c) Antihistamines -> Rash contrast
        ("PI3Ka+Antihistamine", "PI3Ka_No_Antihistamine", "Severe_Rash_SCAR",
         f"{pi3k_alpha_any} AND ({ANTIHIST_Q})",
         f"{pi3k_alpha_any} AND NOT ({ANTIHIST_Q})"),
        ("Alpelisib+Antihistamine", "Alpelisib_No_Antihistamine", "Severe_Rash_SCAR",
         f"{dmap['alpelisib']} AND ({ANTIHIST_Q})",
         f"{dmap['alpelisib']} AND NOT ({ANTIHIST_Q})"),
        ("Inavolisib+Antihistamine", "Inavolisib_No_Antihistamine", "Severe_Rash_SCAR",
         f"{dmap['inavolisib']} AND ({ANTIHIST_Q})",
         f"{dmap['inavolisib']} AND NOT ({ANTIHIST_Q})"),
        # (d) INAVO120 triplet (inavolisib+palbociclib) vs SOLAR-1 doublet (alpelisib+fulvestrant)
        ("Inavolisib+Palbociclib", "Alpelisib+Fulvestrant", "Neutropenia_FN",
         f"{dmap['inavolisib']} AND {dmap['palbociclib']}",
         f"{dmap['alpelisib']} AND {dmap['fulvestrant']}"),
        ("Inavolisib+Palbociclib", "Alpelisib+Fulvestrant", "Stomatitis_Mucositis",
         f"{dmap['inavolisib']} AND {dmap['palbociclib']}",
         f"{dmap['alpelisib']} AND {dmap['fulvestrant']}"),
        ("Inavolisib+Palbociclib", "Alpelisib+Fulvestrant", "Hyperglycemia",
         f"{dmap['inavolisib']} AND {dmap['palbociclib']}",
         f"{dmap['alpelisib']} AND {dmap['fulvestrant']}"),
        ("Inavolisib+Palbociclib", "Alpelisib+Fulvestrant", "Diabetic_Ketoacidosis",
         f"{dmap['inavolisib']} AND {dmap['palbociclib']}",
         f"{dmap['alpelisib']} AND {dmap['fulvestrant']}"),
        ("Inavolisib+Palbociclib", "Alpelisib+Fulvestrant", "Severe_Rash_SCAR",
         f"{dmap['inavolisib']} AND {dmap['palbociclib']}",
         f"{dmap['alpelisib']} AND {dmap['fulvestrant']}"),
        ("Inavolisib+Palbociclib", "Alpelisib+Fulvestrant", "Diarrhea_Colitis",
         f"{dmap['inavolisib']} AND {dmap['palbociclib']}",
         f"{dmap['alpelisib']} AND {dmap['fulvestrant']}"),
    ]
    for lbl, clbl, ae, q1, q2 in ddi_specs:
        all_rows.append(fisher_ddi(lbl, clbl, ae, q1, q2))

    # 3. Case-Level Deduplicated Severity Audit
    print("\n=== CASE-LEVEL DEDUPLICATED SEVERITY AUDIT ===")
    case_summaries = []
    for dname in ("inavolisib", "alpelisib", "capivasertib"):
        for ae in ("Diabetic_Ketoacidosis", "Hyperglycemia", "SCAR_Only", "Severe_Rash_SCAR"):
            case_summaries.append(audit_case_level(dname, dmap[dname], ae, max_pages=5))
    (CACHE_DIR / "case_level_severity.json").write_text(json.dumps(case_summaries, indent=2), encoding="utf-8")

    # 4. Verbatim FDA Prescribing Information Excerpts
    print("\n=== OPENFDA PRESCRIBING INFORMATION ===")
    fetch_fda_labels()

    out_csv = BASE_DIR / "faers_pik3ca_results.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    print(f"\nSaved {len(all_rows)} rows to {out_csv}")


if __name__ == "__main__":
    main()
