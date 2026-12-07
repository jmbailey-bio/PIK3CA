"""Reproducible three-cohort human breast cancer PI3Kalpha RNA-seq audit (GSE255765, GSE345875, GSE207514)."""

import csv
import gzip
import math
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

URLS = {
    "GSE255765_meta": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE255765&targ=gsm&form=text&view=brief",
    "GSE255765_counts": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255765/suppl/GSE255765_NGS3666_CountMatrix.txt.gz",
    "GSE345875_counts": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE345nnn/GSE345875/suppl/GSE345875_gene_count_all_samples.txt.gz",
    "GSE207514_counts": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE207nnn/GSE207514/suppl/GSE207514_RNAseq_T47D_CTRL_NF1KO_annotated_count_table.txt.gz",
}

# Pre-specified 32-gene audit panel covering RTK/FOXO/PI3K feedback, ER axis, cell cycle, lipogenesis/OXPHOS, survival & CellGemma claims
MARKERS = [
    # PI3K/AKT/mTOR core (CellGemma hallucination checks)
    ("PIK3CA", "PI3K_core"),
    ("PIK3R1", "PI3K_core"),
    ("AKT1",   "PI3K_core"),
    ("MTOR",   "PI3K_core"),
    ("PTEN",   "PI3K_core"),
    # Compensatory RTK / FOXO / negative-regulator feedback
    ("ERBB3",   "RTK_FOXO_feedback"),
    ("ERBB2",   "RTK_FOXO_feedback"),
    ("IGF1R",   "RTK_FOXO_feedback"),
    ("INSR",    "RTK_FOXO_feedback"),
    ("IRS1",    "RTK_FOXO_feedback"),
    ("FOXO3",   "RTK_FOXO_feedback"),
    ("FOXO1",   "RTK_FOXO_feedback"),
    ("DDIT4",   "RTK_FOXO_feedback"),
    ("PIK3IP1", "RTK_FOXO_feedback"),
    ("TXNIP",   "RTK_FOXO_feedback"),
    # ER / luminal transcriptional feedback
    ("ESR1",   "ER_luminal"),
    ("PGR",    "ER_luminal"),
    ("GREB1",  "ER_luminal"),
    ("TFF1",   "ER_luminal"),
    ("FOXA1",  "ER_luminal"),
    ("GATA3",  "ER_luminal"),
    # Proliferation & cell cycle arrest
    ("CCND1",  "Cell_cycle"),
    ("MYC",    "Cell_cycle"),
    ("MKI67",  "Cell_cycle"),
    ("CDK4",   "Cell_cycle"),
    ("CDK6",   "Cell_cycle"),
    ("CDKN1B", "Cell_cycle"),
    # De novo lipogenesis & OXPHOS (CellGemma Capivasertib/PROTAC checks)
    ("FASN",   "Lipogenesis_OXPHOS"),
    ("SCD",    "Lipogenesis_OXPHOS"),
    ("ACACA",  "Lipogenesis_OXPHOS"),
    ("ACLY",   "Lipogenesis_OXPHOS"),
    ("SREBF1", "Lipogenesis_OXPHOS"),
    ("MT-ND4", "Lipogenesis_OXPHOS"),
    # Survival & adaptive resistance
    ("BCL2",   "Survival_resistance"),
    ("MCL1",   "Survival_resistance"),
    ("SGK1",   "Survival_resistance"),
    ("PIM1",   "Survival_resistance"),
    ("KAT6A",  "Survival_resistance"),
]


def fetch(key: str, filename: str) -> Path:
    p = CACHE_DIR / filename
    if not p.exists():
        req = urllib.request.Request(URLS[key], headers={"User-Agent": "jmbailey-bio-pik3ca/1.0"})
        with urllib.request.urlopen(req, timeout=90) as r:
            p.write_bytes(r.read())
    return p


def bh_fdr(pvals):
    n = len(pvals)
    if n == 0:
        return []
    order = np.argsort(pvals)
    ranked = np.array(pvals, dtype=float)[order]
    q = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = min(prev, ranked[i] * n / (i + 1))
        q[i] = val
        prev = val
    out = np.empty(n, dtype=float)
    out[order] = np.clip(q, 0.0, 1.0)
    return out.tolist()


def normalize_cpm(df_counts: pd.DataFrame) -> pd.DataFrame:
    totals = df_counts.sum(axis=0).replace(0, np.nan)
    return df_counts.div(totals, axis=1) * 1e6


def run_contrast(cpm_df: pd.DataFrame, cohort: str, contrast: str, trt_cols: list, ctrl_cols: list):
    sub_rows = []
    pvals = []
    for sym, axis in MARKERS:
        if sym not in cpm_df.index:
            continue
        t_vals = cpm_df.loc[sym, trt_cols].to_numpy(dtype=float)
        c_vals = cpm_df.loc[sym, ctrl_cols].to_numpy(dtype=float)
        m_t = float(np.mean(t_vals))
        m_c = float(np.mean(c_vals))
        l2fc = math.log2((m_t + 1.0) / (m_c + 1.0))
        try:
            _, p = mannwhitneyu(t_vals, c_vals, alternative="two-sided", method="exact")
        except Exception:
            _, p = mannwhitneyu(t_vals, c_vals, alternative="two-sided")
        p = float(p)
        pvals.append(p)
        sub_rows.append({
            "cohort": cohort,
            "contrast": contrast,
            "n_trt": len(trt_cols),
            "n_ctrl": len(ctrl_cols),
            "gene": sym,
            "axis": axis,
            "ctrl_cpm": round(m_c, 2),
            "trt_cpm": round(m_t, 2),
            "log2fc": round(l2fc, 3),
            "p_value": p,
        })
    qvals = bh_fdr(pvals)
    for row, q in zip(sub_rows, qvals):
        row["q_value"] = round(q, 6)
        row["p_value"] = round(row["p_value"], 6)
    return sub_rows


def load_gse345875():
    p = fetch("GSE345875_counts", "GSE345875_gene_count_all_samples.txt.gz")
    with gzip.open(p, "rt") as f:
        df = pd.read_csv(f, sep="\t")
    sample_cols = [c for c in df.columns if any(c.startswith(k) for k in ("DMSO_", "INAVO_", "ZEN_", "COMBO_"))]
    ens_to_sym = dict(zip(df["gene_id"].astype(str), df["gene_name"].astype(str)))
    mat = df[["gene_name"] + sample_cols].dropna(subset=["gene_name"]).groupby("gene_name")[sample_cols].sum()
    cpm = normalize_cpm(mat)
    return cpm, ens_to_sym, sample_cols


def load_gse255765(ens_to_sym: dict):
    meta_p = fetch("GSE255765_meta", "GSE255765_gsm.txt")
    txt = meta_p.read_text(encoding="utf-8", errors="replace")
    samps, cur = [], {}
    for l in txt.splitlines():
        if l.startswith("^SAMPLE = "):
            if cur:
                samps.append(cur)
            cur = {"gsm": l.split(" = ")[1], "title": "", "chars": {}}
        elif l.startswith("!Sample_title = "):
            cur["title"] = l.split(" = ", 1)[1]
        elif l.startswith("!Sample_characteristics_ch1 = "):
            kv = l.split(" = ", 1)[1]
            if ": " in kv:
                k, v = kv.split(": ", 1)
                cur["chars"][k.strip().lower()] = v.strip()
    if cur:
        samps.append(cur)

    # Map SAM IDs (from title "LIB..._SAM...") to (cell_line, arm, timepoint)
    sam_meta = {}
    for s in samps:
        parts = s["title"].split("_")
        sam_id = parts[-1]
        trt_full = s["chars"].get("treatment", "")
        arm = trt_full.rsplit("_", 1)[0] if "_" in trt_full else trt_full
        tp = trt_full.rsplit("_", 1)[1] if "_" in trt_full else ""
        cline = s["chars"].get("cell line", "")
        sam_meta[sam_id] = {"gsm": s["gsm"], "cell_line": cline, "arm": arm, "timepoint": tp}

    cnt_p = fetch("GSE255765_counts", "GSE255765_NGS3666_CountMatrix.txt.gz")
    with gzip.open(cnt_p, "rt") as f:
        df = pd.read_csv(f, sep="\t", index_col=0)
    df.index = df.index.astype(str).str.split(".").str[0]
    df["gene_name"] = df.index.map(lambda x: ens_to_sym.get(x, x))
    sample_cols = [c for c in df.columns if c != "gene_name"]
    mat = df.groupby("gene_name")[sample_cols].sum()
    cpm = normalize_cpm(mat)
    return cpm, sam_meta


def load_gse207514():
    p = fetch("GSE207514_counts", "GSE207514_T47D_counts.txt.gz")
    with gzip.open(p, "rt") as f:
        df = pd.read_csv(f, sep="\t")
    sample_cols = [c for c in df.columns if c.startswith("CTR_") or c.startswith("NF1_")]
    mat = df[["SYMBOL"] + sample_cols].dropna(subset=["SYMBOL"]).groupby("SYMBOL")[sample_cols].sum()
    cpm = normalize_cpm(mat)
    return cpm, sample_cols


def main():
    cpm345, ens_to_sym, cols345 = load_gse345875()
    cpm255, sam_meta = load_gse255765(ens_to_sym)
    cpm207, cols207 = load_gse207514()

    print(f"Loaded GSE255765: {cpm255.shape[1]} samples, {cpm255.shape[0]} genes")
    print(f"Loaded GSE345875: {cpm345.shape[1]} samples, {cpm345.shape[0]} genes")
    print(f"Loaded GSE207514: {cpm207.shape[1]} samples (count table; 12 GEO records), {cpm207.shape[0]} genes")

    # Verify all markers mapped in GSE255765
    missing255 = [m for m, _ in MARKERS if m not in cpm255.index]
    missing345 = [m for m, _ in MARKERS if m not in cpm345.index]
    missing207 = [m for m, _ in MARKERS if m not in cpm207.index]
    print(f"Missing markers -> GSE255765: {missing255} | GSE345875: {missing345} | GSE207514: {missing207}")

    def arm_cols(arm_name, cline=None):
        return [
            sid for sid in cpm255.columns
            if sid in sam_meta and sam_meta[sid]["arm"] == arm_name
            and (cline is None or sam_meta[sid]["cell_line"] == cline)
        ]

    all_rows = []
    # GSE255765 contrasts (n=8 vs n=8 pooled across MCF-7 + MCF-7.S1, 24h + 96h)
    dmso_all = arm_cols("DMSO")
    for label, arm in [
        ("Inavolisib_vs_DMSO", "Inavolisib"),
        ("Giredestrant_vs_DMSO", "Giredestrant"),
        ("Palbociclib_vs_DMSO", "Palbociclib"),
        ("Giredestrant+Inavolisib_vs_DMSO", "Giredestrant/Inavolisib"),
        ("Palbociclib+Inavolisib_vs_DMSO", "Palbociclib/Inavolisib"),
        ("Triplet_Palbo+Gir+Inavo_vs_DMSO", "Palbociclib/Giredestrant/Inavolisib"),
    ]:
        all_rows.extend(run_contrast(cpm255, "GSE255765_MCF7", label, arm_cols(arm), dmso_all))

    # GSE345875 contrasts (SUM159 PIK3CA-H1047L, Oct 2026)
    dmso345 = [c for c in cols345 if c.startswith("DMSO_")]
    inavo345 = [c for c in cols345 if c.startswith("INAVO_")]
    zen345 = [c for c in cols345 if c.startswith("ZEN_")]
    combo345 = [c for c in cols345 if c.startswith("COMBO_")]
    all_rows.extend(run_contrast(cpm345, "GSE345875_SUM159", "Inavolisib_vs_DMSO", inavo345, dmso345))
    all_rows.extend(run_contrast(cpm345, "GSE345875_SUM159", "ZEN3694_BETi_vs_DMSO", zen345, dmso345))
    all_rows.extend(run_contrast(cpm345, "GSE345875_SUM159", "Inavolisib+ZEN3694_vs_DMSO", combo345, dmso345))

    # GSE207514 contrasts (T47D PIK3CA-H1047R, BYL719/alpelisib +/- NF1 KO)
    ctr_veh = [c for c in cols207 if c.startswith("CTR_Veh_")]
    ctr_byl = [c for c in cols207 if c.startswith("CTR_BYL_")]
    nf1_veh = [c for c in cols207 if c.startswith("NF1_Veh_")]
    nf1_byl = [c for c in cols207 if c.startswith("NF1_BYL_")]
    all_rows.extend(run_contrast(cpm207, "GSE207514_T47D", "BYL719_Pooled_vs_DMSO", ctr_byl + nf1_byl, ctr_veh + nf1_veh))
    all_rows.extend(run_contrast(cpm207, "GSE207514_T47D", "CTRL_BYL719_vs_DMSO", ctr_byl, ctr_veh))
    all_rows.extend(run_contrast(cpm207, "GSE207514_T47D", "NF1KO_BYL719_vs_DMSO", nf1_byl, nf1_veh))

    out_csv = BASE_DIR / "geo_pik3ca_audit_results.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    print(f"\nSaved {len(all_rows)} rows to {out_csv}\n")

    # Print key summary table for primary arms
    df_res = pd.DataFrame(all_rows)
    show_arms = [
        ("GSE255765_MCF7", "Inavolisib_vs_DMSO", "MCF7_Inavo"),
        ("GSE255765_MCF7", "Giredestrant+Inavolisib_vs_DMSO", "MCF7_Gir+Ina"),
        ("GSE255765_MCF7", "Triplet_Palbo+Gir+Inavo_vs_DMSO", "MCF7_Triplet"),
        ("GSE345875_SUM159", "Inavolisib_vs_DMSO", "SUM159_Inavo"),
        ("GSE345875_SUM159", "Inavolisib+ZEN3694_vs_DMSO", "SUM159_Combo"),
        ("GSE207514_T47D", "BYL719_Pooled_vs_DMSO", "T47D_BYL_Pool"),
        ("GSE207514_T47D", "CTRL_BYL719_vs_DMSO", "T47D_CTRL_BYL"),
    ]
    key_genes = [
        "ERBB3", "FOXO3", "FOXO1", "INSR", "IGF1R", "IRS1", "DDIT4", "PIK3IP1", "TXNIP",
        "ESR1", "PGR", "GREB1", "PIK3CA", "AKT1", "MTOR", "PTEN",
        "CCND1", "MYC", "MKI67", "CDK4", "CDKN1B",
        "FASN", "SCD", "ACACA", "ACLY", "SREBF1", "BCL2", "MCL1", "SGK1", "PIM1",
    ]
    hdr = f"{'Gene':8s} | " + " | ".join(f"{lbl:14s}" for _, _, lbl in show_arms)
    print(hdr)
    print("-" * len(hdr))
    for g in key_genes:
        cells = []
        for coh, con, _ in show_arms:
            sub = df_res[(df_res["cohort"] == coh) & (df_res["contrast"] == con) & (df_res["gene"] == g)]
            if sub.empty:
                cells.append(f"{'n/a':14s}")
            else:
                r = sub.iloc[0]
                star = "***" if r["q_value"] < 0.001 else ("**" if r["q_value"] < 0.01 else ("*" if r["q_value"] < 0.05 else ""))
                cells.append(f"{r['log2fc']:+6.2f}{star:3s}({r['q_value']:.2g})"[:14].ljust(14))
        print(f"{g:8s} | " + " | ".join(cells))


if __name__ == "__main__":
    main()
