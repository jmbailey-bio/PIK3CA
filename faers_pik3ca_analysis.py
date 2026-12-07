"""Global, breast-cancer-stratified, real-world DDI, case-level, and full-text FDA-label OpenFDA FAERS audit for PI3Kalpha/AKT inhibitors."""

import csv
import json
import math
import re
import statistics
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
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
    "Pure_DKA": [
        "DIABETIC KETOACIDOSIS",
        "EUGLYCAEMIC DIABETIC KETOACIDOSIS",
        "KETOACIDOSIS",
    ],
    "DKA_HHNKS": [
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


def fetch_json(url: str, retries: int = 5):
    """Fetch JSON from OpenFDA; treat explicit HTTP 404 NOT_FOUND as zero matches, raise RuntimeError on exhausted retries."""
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-pik3ca/1.1"})
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.loads(r.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 404:
                body = ""
                try:
                    body = e.read().decode("utf-8", errors="replace")
                except Exception:
                    pass
                err_code = ""
                err_msg = ""
                try:
                    eb = json.loads(body)
                    err_obj = eb.get("error", {}) if isinstance(eb, dict) else {}
                    err_code = str(err_obj.get("code") or "")
                    err_msg = str(err_obj.get("message") or "")
                except Exception:
                    pass
                if err_code == "NOT_FOUND" and "No matches found" in err_msg:
                    return {"meta": {"results": {"total": 0}}, "results": []}
                last_err = RuntimeError(f"Unexpected HTTP 404 (code={err_code!r}) for {url}: {body[:200]}")
            else:
                last_err = e
            time.sleep(0.8 * (attempt + 1))
        except Exception as e:
            last_err = e
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"OpenFDA request failed after {retries} attempts for {url}: {last_err}")


def faers_count(search_q: str) -> int:
    url = f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=1"
    d = fetch_json(url)
    time.sleep(0.18)
    meta_res = d.get("meta", {}).get("results") if isinstance(d, dict) else None
    if not isinstance(meta_res, dict) or not isinstance(meta_res.get("total"), int):
        raise RuntimeError(f"Invalid OpenFDA count response (missing meta.results.total) for {url}: {str(d)[:200]}")
    return int(meta_res["total"])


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
        # Report-level suspect filter (drugcharacterization:1 denotes Suspect in OpenFDA FAERS)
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
                "pct": round(pct, 6),
                "comp_pct": "",
                "ror_or_or": round(ror, 6) if ror is not None else "",
                "ci_lo": round(lo, 6) if lo is not None else "",
                "ci_hi": round(hi, 6) if hi is not None else "",
                "prr": round(prr, 6) if prr is not None else "",
                "ic025": round(ic025, 6) if ic025 is not None else "",
                "fisher_p": "",
                "signal": sig,
            })
    return rows


def fisher_ddi(cohort_label: str, label: str, comp_label: str, ae_name: str, q_exp: str, q_ref: str):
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
    print(f"  DDI [{cohort_label:20s}] {label:28s} vs {comp_label:26s} | {ae_name:20s} | {a1}/{n1} ({pct1:5.2f}%) vs {a2}/{n2} ({pct2:5.2f}%) | OR={or_s} p={p_s}")
    return {
        "section": "ddi_fisher",
        "cohort": cohort_label,
        "drug": label,
        "comparator": comp_label,
        "ae": ae_name,
        "a": a1,
        "n_drug": n1,
        "n_ae_or_comp_a": a2,
        "n_cohort_or_comp_n": n2,
        "pct": round(pct1, 6),
        "comp_pct": round(pct2, 6),
        "ror_or_or": round(orr, 6) if (orr is not None and math.isfinite(orr)) else ("inf" if orr is not None else ""),
        "ci_lo": round(lo, 6) if lo is not None else "",
        "ci_hi": round(hi, 6) if hi is not None else "",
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
    """Deduplicate safetyreportid records and compute fatality, hospitalization, exact drug-level suspect attribution, indications, countries, and start-to-stop/receipt duration."""
    ae_q = ae_expr(AE_CLUSTERS[ae_name])
    q = f"({drug_q} AND patient.drug.drugcharacterization:1) AND ({ae_q})"
    seen = {}
    total_reported = 0
    for page in range(max_pages):
        skip = page * 100
        url = f"{API_EVENT}?search={urllib.parse.quote(q)}&limit=100&skip={skip}"
        d = fetch_json(url)
        time.sleep(0.18)
        meta_res = d.get("meta", {}).get("results") if isinstance(d, dict) else None
        if not isinstance(meta_res, dict) or not isinstance(meta_res.get("total"), int):
            raise RuntimeError(f"Invalid OpenFDA pagination response (missing meta.results.total) for {url}: {str(d)[:200]}")
        total_reported = int(meta_res["total"])
        res = d.get("results")
        if total_reported == 0:
            break
        if not isinstance(res, list):
            raise RuntimeError(f"Invalid OpenFDA pagination response (results not a list) for {url}: {str(d)[:200]}")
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
                country = (rec.get("occurcountry") or "UNSPECIFIED").upper()
                pts = {(rx.get("reactionmeddrapt") or "").upper() for rx in rec.get("patient", {}).get("reaction", [])}

                # Check target drug-level suspect coding, start-to-stop/receipt duration, and indications
                dur_days = None
                rec_dt = parse_yyyymmdd(rec.get("receiptdate"))
                exact_drug_suspect = False
                ind_texts = []
                matched_ind_texts = []
                for dr in rec.get("patient", {}).get("drug", []):
                    ind = (dr.get("drugindication") or "").lower()
                    if ind:
                        ind_texts.append(ind)
                    gn = " ".join(dr.get("openfda", {}).get("generic_name", [])).lower()
                    mp = (dr.get("medicinalproduct") or "").lower()
                    if drug_name in gn or drug_name in mp:
                        if ind:
                            matched_ind_texts.append(ind)
                        if str(dr.get("drugcharacterization") or "") == "1":
                            exact_drug_suspect = True
                        if dur_days is None:
                            st = parse_yyyymmdd(dr.get("drugstartdate"))
                            en = parse_yyyymmdd(dr.get("drugenddate")) or rec_dt
                            if st and en and 0 <= (en - st).days <= 1825:
                                dur_days = (en - st).days

                ind_blob = " | ".join(ind_texts)
                matched_ind_blob = " | ".join(matched_ind_texts)
                is_breast_entry = any(k in matched_ind_blob for k in ("breast cancer", "breast neoplasm", "metastatic breast", "invasive ductal", "hormone receptor")) or ("breast" in matched_ind_blob)
                is_breast = any(k in ind_blob for k in ("breast cancer", "breast neoplasm", "metastatic breast", "invasive ductal", "hormone receptor"))
                is_breast_broad = "breast" in ind_blob
                is_prostate = "prostate" in ind_blob

                seen[rid] = {
                    "ver": ver,
                    "death": death,
                    "hosp": hosp,
                    "lt": lt,
                    "days": dur_days,
                    "exact_suspect": exact_drug_suspect,
                    "country": country,
                    "is_breast_entry": is_breast_entry,
                    "is_breast": is_breast,
                    "is_breast_broad": is_breast_broad,
                    "is_prostate": is_prostate,
                    "pts": sorted(pts),
                }
        if skip + 100 >= total_reported:
            break

    n_uniq = len(seen)
    n_exact_susp = sum(v["exact_suspect"] for v in seen.values())
    n_death = sum(v["death"] for v in seen.values())
    n_hosp = sum(v["hosp"] for v in seen.values())
    n_lt = sum(v["lt"] for v in seen.values())
    days_list = [v["days"] for v in seen.values() if v["days"] is not None]
    med_d = round(statistics.median(days_list), 1) if days_list else None
    iqr_lo = round(statistics.quantiles(days_list, n=4)[0], 1) if len(days_list) >= 4 else None
    iqr_hi = round(statistics.quantiles(days_list, n=4)[2], 1) if len(days_list) >= 4 else None

    fatal_recs = [v for v in seen.values() if v["death"]]
    fatal_countries = dict(Counter(v["country"] for v in fatal_recs).most_common())
    fatal_breast_entry = sum(v["is_breast_entry"] for v in fatal_recs)
    fatal_breast_strict = sum(v["is_breast"] for v in fatal_recs)
    fatal_breast_broad = sum(v["is_breast_broad"] for v in fatal_recs)
    fatal_prostate = sum(v["is_prostate"] for v in fatal_recs)

    pt_counts = Counter()
    for v in seen.values():
        for pt in AE_CLUSTERS[ae_name]:
            if pt in v["pts"]:
                pt_counts[pt] += 1

    summary = {
        "drug": drug_name,
        "ae": ae_name,
        "api_total": total_reported,
        "sampled_unique_ids": n_uniq,
        "exact_drug_suspect_n": n_exact_susp,
        "fatal_n": n_death,
        "fatal_pct": round(100.0 * n_death / n_uniq, 1) if n_uniq else 0.0,
        "fatal_breast_entry_n": fatal_breast_entry,
        "fatal_breast_strict_n": fatal_breast_strict,
        "fatal_breast_broad_n": fatal_breast_broad,
        "fatal_prostate_n": fatal_prostate,
        "fatal_countries": fatal_countries,
        "hosp_n": n_hosp,
        "hosp_pct": round(100.0 * n_hosp / n_uniq, 1) if n_uniq else 0.0,
        "lifethreat_n": n_lt,
        "lifethreat_pct": round(100.0 * n_lt / n_uniq, 1) if n_uniq else 0.0,
        "duration_n": len(days_list),
        "median_start_to_stop_or_receipt_days": med_d,
        "iqr_days": f"{iqr_lo}-{iqr_hi}" if iqr_lo is not None else "",
        "pt_counts": dict(pt_counts),
    }
    print(
        f"  CASE {drug_name:12s} | {ae_name:18s} | uniq={n_uniq:4d}/{total_reported:4d} (exact_susp={n_exact_susp}) | "
        f"fatal={n_death} ({summary['fatal_pct']}%, BC={fatal_breast_strict}/{fatal_breast_broad}, Pr={fatal_prostate}) | "
        f"hosp={n_hosp} ({summary['hosp_pct']}%) | med_dur={med_d}d (n={len(days_list)}/{n_uniq})"
    )
    if fatal_recs and ae_name in ("Pure_DKA", "DKA_HHNKS"):
        print(f"       fatal_countries={fatal_countries} | pt_counts={dict(pt_counts)}")
    if ae_name == "SCAR_Only" and n_uniq:
        print(f"       SCAR pt_counts={dict(pt_counts)}")
    return summary


def fetch_fda_labels():
    """Fetch FULL UNTRUNCATED 2026 FDA Prescribing Information text and audit SGLT2i, ketone, and SCAR mentions."""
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
        if not res:
            raise RuntimeError(f"FDA label not found for {brand}/{generic}")
        rec = res[0]
        sec2 = "\n".join(rec.get("dosage_and_administration") or [])
        sec5 = "\n".join(rec.get("warnings_and_cautions") or rec.get("warnings") or [])
        sec7 = "\n".join(rec.get("drug_interactions") or [])
        full_blob = "\n".join(
            "\n".join(v) for v in rec.values() if isinstance(v, list) and all(isinstance(x, str) for x in v)
        )

        def count_pat(txt, pat):
            return len(re.findall(pat, txt, flags=re.IGNORECASE))

        audit = {
            "effective_time": rec.get("effective_time", ""),
            "sec2_len": len(sec2),
            "sec5_len": len(sec5),
            "sec7_len": len(sec7),
            "full_text_len": len(full_blob),
            "sglt2_sec2_hits": count_pat(sec2, r"sglt2|sodium[- ]glucose"),
            "sglt2_sec5_hits": count_pat(sec5, r"sglt2|sodium[- ]glucose"),
            "sglt2_sec7_hits": count_pat(sec7, r"sglt2|sodium[- ]glucose"),
            "sglt2_full_hits": count_pat(full_blob, r"sglt2|sodium[- ]glucose"),
            "ketone_full_hits": count_pat(full_blob, r"ketone|hydroxybutyrate|beta[- ]hydroxy"),
            "ketoacidosis_full_hits": count_pat(full_blob, r"ketoacidosis"),
            "metformin_full_hits": count_pat(full_blob, r"metformin"),
            "erythema_multiforme_full_hits": count_pat(full_blob, r"erythema multiforme"),
            "dress_full_hits": count_pat(full_blob, r"\bDRESS\b|eosinophilia and systemic symptoms"),
            "sjs_full_hits": count_pat(full_blob, r"stevens[- ]johnson|\bSJS\b"),
            "ten_full_hits": count_pat(full_blob, r"toxic epidermal necrolysis|\bTEN\b"),
            "dosage_sec2": sec2,
            "warnings_sec5": sec5,
            "ddi_sec7": sec7,
        }
        labels[brand] = audit
        print(
            f"  LABEL {brand:8s} | eff={audit['effective_time']} | full={audit['full_text_len']}ch | "
            f"SGLT2(s2/s5/s7/all)={audit['sglt2_sec2_hits']}/{audit['sglt2_sec5_hits']}/{audit['sglt2_sec7_hits']}/{audit['sglt2_full_hits']} | "
            f"ketone={audit['ketone_full_hits']} | EM={audit['erythema_multiforme_full_hits']} DRESS={audit['dress_full_hits']} "
            f"SJS={audit['sjs_full_hits']} TEN={audit['ten_full_hits']}"
        )
    (CACHE_DIR / "fda_labels_full_audit.json").write_text(json.dumps(labels, indent=2), encoding="utf-8")
    return labels


def main():
    all_rows = []
    # 1. Global & Breast-Cancer-Stratified Disproportionality (including BOTH Pure_DKA and DKA_HHNKS)
    all_rows.extend(run_cohort("Global_FAERS", ""))
    all_rows.extend(run_cohort("BreastCancer_Only", BC_IND))

    # 2. Real-World Co-Administration DDIs (Global Any-Role AND Strictly Breast-Cancer-Only)
    print("\n=== REAL-WORLD CO-ADMINISTRATION DDI FISHER EXACT TESTS ===")
    dmap = dict(DRUGS)
    pi3k_any = f'({dmap["alpelisib"]} OR {dmap["inavolisib"]} OR {dmap["capivasertib"]})'
    pi3k_alpha_any = f'({dmap["alpelisib"]} OR {dmap["inavolisib"]})'

    # (a) SGLT2i vs Metformin-only -> BOTH Pure_DKA (3 ketoacidosis PTs) AND DKA_HHNKS (5-PT composite)
    #     Evaluated BOTH in Global Any-Role AND Strictly Breast-Cancer-Only!
    ddi_specs = []
    for ae_end in ("Pure_DKA", "DKA_HHNKS"):
        # Global Any-Role
        ddi_specs.extend([
            ("RealWorld_AnyRole", "PI3K/AKT+SGLT2i", "PI3K/AKT+Metformin_Only", ae_end,
             f"{pi3k_any} AND ({SGLT2_Q})",
             f"{pi3k_any} AND ({METFORMIN_Q}) AND NOT ({SGLT2_Q})"),
            ("RealWorld_AnyRole", "Alpelisib+SGLT2i", "Alpelisib+Metformin_Only", ae_end,
             f"{dmap['alpelisib']} AND ({SGLT2_Q})",
             f"{dmap['alpelisib']} AND ({METFORMIN_Q}) AND NOT ({SGLT2_Q})"),
            ("RealWorld_AnyRole", "Inavolisib+SGLT2i", "Inavolisib+Metformin_Only", ae_end,
             f"{dmap['inavolisib']} AND ({SGLT2_Q})",
             f"{dmap['inavolisib']} AND ({METFORMIN_Q}) AND NOT ({SGLT2_Q})"),
            ("RealWorld_AnyRole", "Capivasertib+SGLT2i", "Capivasertib+Metformin_Only", ae_end,
             f"{dmap['capivasertib']} AND ({SGLT2_Q})",
             f"{dmap['capivasertib']} AND ({METFORMIN_Q}) AND NOT ({SGLT2_Q})"),
            ("RealWorld_AnyRole", "Alpelisib+SGLT2i", "Alpelisib_No_SGLT2i", ae_end,
             f"{dmap['alpelisib']} AND ({SGLT2_Q})",
             f"{dmap['alpelisib']} AND NOT ({SGLT2_Q})"),
            # Strictly Breast-Cancer-Only Any-Role
            ("BreastCancer_AnyRole", "PI3K/AKT+SGLT2i", "PI3K/AKT+Metformin_Only", ae_end,
             f"({BC_IND}) AND {pi3k_any} AND ({SGLT2_Q})",
             f"({BC_IND}) AND {pi3k_any} AND ({METFORMIN_Q}) AND NOT ({SGLT2_Q})"),
            ("BreastCancer_AnyRole", "Alpelisib+SGLT2i", "Alpelisib+Metformin_Only", ae_end,
             f"({BC_IND}) AND {dmap['alpelisib']} AND ({SGLT2_Q})",
             f"({BC_IND}) AND {dmap['alpelisib']} AND ({METFORMIN_Q}) AND NOT ({SGLT2_Q})"),
            ("BreastCancer_AnyRole", "Inavolisib+SGLT2i", "Inavolisib+Metformin_Only", ae_end,
             f"({BC_IND}) AND {dmap['inavolisib']} AND ({SGLT2_Q})",
             f"({BC_IND}) AND {dmap['inavolisib']} AND ({METFORMIN_Q}) AND NOT ({SGLT2_Q})"),
            ("BreastCancer_AnyRole", "Capivasertib+SGLT2i", "Capivasertib+Metformin_Only", ae_end,
             f"({BC_IND}) AND {dmap['capivasertib']} AND ({SGLT2_Q})",
             f"({BC_IND}) AND {dmap['capivasertib']} AND ({METFORMIN_Q}) AND NOT ({SGLT2_Q})"),
            # Background FAERS SGLT2i vs Metformin-Only (excluding PI3K/AKT inhibitors)
            ("Background_NonPI3K", "SGLT2i_NoPI3K", "MetforminOnly_NoPI3K", ae_end,
             f"({SGLT2_Q}) AND NOT {pi3k_any}",
             f"({METFORMIN_Q}) AND NOT ({SGLT2_Q}) AND NOT {pi3k_any}"),
        ])

    # (b) Systemic corticosteroids -> Hyperglycemia & DKA_HHNKS / Pure_DKA
    ddi_specs.extend([
        ("RealWorld_AnyRole", "PI3Ka+Steroids", "PI3Ka_No_Steroids", "Hyperglycemia",
         f"{pi3k_alpha_any} AND ({STEROID_Q})",
         f"{pi3k_alpha_any} AND NOT ({STEROID_Q})"),
        ("RealWorld_AnyRole", "PI3Ka+Steroids", "PI3Ka_No_Steroids", "DKA_HHNKS",
         f"{pi3k_alpha_any} AND ({STEROID_Q})",
         f"{pi3k_alpha_any} AND NOT ({STEROID_Q})"),
        ("RealWorld_AnyRole", "PI3Ka+Steroids", "PI3Ka_No_Steroids", "Pure_DKA",
         f"{pi3k_alpha_any} AND ({STEROID_Q})",
         f"{pi3k_alpha_any} AND NOT ({STEROID_Q})"),
        ("RealWorld_AnyRole", "Alpelisib+Steroids", "Alpelisib_No_Steroids", "DKA_HHNKS",
         f"{dmap['alpelisib']} AND ({STEROID_Q})",
         f"{dmap['alpelisib']} AND NOT ({STEROID_Q})"),
        ("RealWorld_AnyRole", "Inavolisib+Steroids", "Inavolisib_No_Steroids", "Hyperglycemia",
         f"{dmap['inavolisib']} AND ({STEROID_Q})",
         f"{dmap['inavolisib']} AND NOT ({STEROID_Q})"),
        # (c) Antihistamines -> Rash contrast
        ("RealWorld_AnyRole", "PI3Ka+Antihistamine", "PI3Ka_No_Antihistamine", "Severe_Rash_SCAR",
         f"{pi3k_alpha_any} AND ({ANTIHIST_Q})",
         f"{pi3k_alpha_any} AND NOT ({ANTIHIST_Q})"),
        ("RealWorld_AnyRole", "Alpelisib+Antihistamine", "Alpelisib_No_Antihistamine", "Severe_Rash_SCAR",
         f"{dmap['alpelisib']} AND ({ANTIHIST_Q})",
         f"{dmap['alpelisib']} AND NOT ({ANTIHIST_Q})"),
        ("RealWorld_AnyRole", "Inavolisib+Antihistamine", "Inavolisib_No_Antihistamine", "Severe_Rash_SCAR",
         f"{dmap['inavolisib']} AND ({ANTIHIST_Q})",
         f"{dmap['inavolisib']} AND NOT ({ANTIHIST_Q})"),
        # (d) Real-world regimen contrast: Inavolisib+Palbociclib vs Alpelisib+Fulvestrant
        ("RealWorld_AnyRole", "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant", "Neutropenia_FN",
         f"{dmap['inavolisib']} AND {dmap['palbociclib']}",
         f"{dmap['alpelisib']} AND {dmap['fulvestrant']}"),
        ("RealWorld_AnyRole", "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant", "Stomatitis_Mucositis",
         f"{dmap['inavolisib']} AND {dmap['palbociclib']}",
         f"{dmap['alpelisib']} AND {dmap['fulvestrant']}"),
        ("RealWorld_AnyRole", "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant", "Hyperglycemia",
         f"{dmap['inavolisib']} AND {dmap['palbociclib']}",
         f"{dmap['alpelisib']} AND {dmap['fulvestrant']}"),
        ("RealWorld_AnyRole", "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant", "DKA_HHNKS",
         f"{dmap['inavolisib']} AND {dmap['palbociclib']}",
         f"{dmap['alpelisib']} AND {dmap['fulvestrant']}"),
        ("RealWorld_AnyRole", "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant", "Pure_DKA",
         f"{dmap['inavolisib']} AND {dmap['palbociclib']}",
         f"{dmap['alpelisib']} AND {dmap['fulvestrant']}"),
        ("RealWorld_AnyRole", "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant", "Severe_Rash_SCAR",
         f"{dmap['inavolisib']} AND {dmap['palbociclib']}",
         f"{dmap['alpelisib']} AND {dmap['fulvestrant']}"),
        ("RealWorld_AnyRole", "Inavolisib+Palbociclib", "Alpelisib+Fulvestrant", "Diarrhea_Colitis",
         f"{dmap['inavolisib']} AND {dmap['palbociclib']}",
         f"{dmap['alpelisib']} AND {dmap['fulvestrant']}"),
    ])

    for coh_lbl, lbl, clbl, ae, q1, q2 in ddi_specs:
        all_rows.append(fisher_ddi(coh_lbl, lbl, clbl, ae, q1, q2))

    # Channeling & Co-Reporting Diagnostics
    print("\n=== CHANNELING & CO-REPORTING DIAGNOSTICS ===")
    n_sglt2_global = faers_count(f"{pi3k_any} AND ({SGLT2_Q})")
    n_sglt2_met_global = faers_count(f"{pi3k_any} AND ({SGLT2_Q}) AND ({METFORMIN_Q})")
    n_sglt2_bc = faers_count(f"({BC_IND}) AND {pi3k_any} AND ({SGLT2_Q})")
    n_sglt2_met_bc = faers_count(f"({BC_IND}) AND {pi3k_any} AND ({SGLT2_Q}) AND ({METFORMIN_Q})")
    n_inavo_palbo = faers_count(f"{dmap['inavolisib']} AND {dmap['palbociclib']}")
    n_inavo_palbo_fulv = faers_count(f"{dmap['inavolisib']} AND {dmap['palbociclib']} AND {dmap['fulvestrant']}")
    diagnostics = {
        "sglt2_global_n": n_sglt2_global,
        "sglt2_with_metformin_global_n": n_sglt2_met_global,
        "sglt2_with_metformin_global_pct": round(100.0 * n_sglt2_met_global / n_sglt2_global, 1) if n_sglt2_global else 0.0,
        "sglt2_bc_n": n_sglt2_bc,
        "sglt2_with_metformin_bc_n": n_sglt2_met_bc,
        "sglt2_with_metformin_bc_pct": round(100.0 * n_sglt2_met_bc / n_sglt2_bc, 1) if n_sglt2_bc else 0.0,
        "inavo_palbo_n": n_inavo_palbo,
        "inavo_palbo_fulv_n": n_inavo_palbo_fulv,
    }
    print(" ", json.dumps(diagnostics, indent=2))
    (CACHE_DIR / "ddi_diagnostics.json").write_text(json.dumps(diagnostics, indent=2), encoding="utf-8")

    # 3. Case-Level Deduplicated Severity Audit (BOTH Pure_DKA and DKA_HHNKS)
    print("\n=== CASE-LEVEL DEDUPLICATED SEVERITY AUDIT ===")
    case_summaries = []
    for dname in ("inavolisib", "alpelisib", "capivasertib"):
        for ae in ("Pure_DKA", "DKA_HHNKS", "Hyperglycemia", "SCAR_Only", "Severe_Rash_SCAR"):
            case_summaries.append(audit_case_level(dname, dmap[dname], ae, max_pages=5))
    (CACHE_DIR / "case_level_severity.json").write_text(json.dumps(case_summaries, indent=2), encoding="utf-8")

    # 4. Full Untruncated FDA Prescribing Information Audit
    print("\n=== OPENFDA PRESCRIBING INFORMATION (FULL UNTRUNCATED) ===")
    fetch_fda_labels()

    out_csv = BASE_DIR / "faers_pik3ca_results.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    print(f"\nSaved {len(all_rows)} rows to {out_csv}")


if __name__ == "__main__":
    main()
