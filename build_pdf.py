"""Compile PIK3CA_Verified_AI_Target_Triage_Preprint.md into a typeset 300-DPI preprint PDF."""

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "PIK3CA_Verified_AI_Target_Triage_Preprint.md"
PDF_PATH = BASE_DIR / "PIK3CA_Verified_AI_Target_Triage_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/Figure1_PIK3CA_DepMap_and_GEO_Audit.png": (
        "Figure 1. Broad DepMap Breast PIK3CA Co-Dependencies and Three-Cohort Human Breast Cancer RNA-Seq Audit. "
        "(A) Broad DepMap CRISPR essentiality rates (geneEffect < −0.5) and medians across N = 29 breast PIK3CA-dependent "
        "lines (Pearson r across N = 53 breast lines; 1,208 pan-cancer lines total) highlight CCND1 (96.6%, median −1.79), "
        "CDK4 (86.2% vs. CDK6 20.7%), and MCL1 (75.9% vs. BCL2 0.0%) alongside top lineage correlations ERBB2 (r = +0.735), "
        "FOXA1 (r = +0.664), and ERBB3 (r = +0.623). (B) Empirical log2FC heatmap across 54 displayed profiles (90 loaded) "
        "spanning luminal ER+ GSE255765 (MCF-7 E545K), TNBC GSE345875 (SUM159 H1047L; all q > 0.05, directional replication), "
        "and luminal ER+ GSE207514 (T47D H1047R), refuting CellGemma's −ERBB3/−FOXO3/−PIK3CA/−PTEN feedback collapse in "
        "luminal breast cancer while confirming triplet MKI67 (−2.42***)/CCND1 (−1.44***)/PGR (−3.22***)/SCD (−2.15***) "
        "suppression alongside persistent INSR (+1.15***), ERBB3 (+0.89*), and MCL1 (+0.35**) elevation."
    ),
    "figures/Figure2_PIK3CA_Stratified_FAERS_Forest_Plot.png": (
        "Figure 2. Strictly Breast-Cancer-Stratified OpenFDA FAERS Active Comparators and Pure DKA vs. DKA/HHNKS DDIs. "
        "(A) Strictly breast-cancer-only (N = 325,567) report-level suspect ROR (95% CI, log scale) across HR+/HER2− "
        "therapies showing inavolisib leading hyperglycemia (45.9%, ROR 48.95) and Pure DKA (5.9%, ROR 47.50) alongside "
        "capivasertib's #1 SCAR_Only signal (4.7%, ROR 24.59; 82 erythema multiforme, 18 SJS globally) and high global "
        "Pure DKA death-flag share (34% fatal [36/105]; 31% [37/121] for DKA/HHNKS). (B) Exact two-sided Fisher's exact "
        "real-world DDIs showing elevated Pure DKA reporting odds for PI3Kα/AKT + SGLT2i vs. metformin-only both within "
        "breast cancer (19.3% vs. 4.7%, OR 4.89, p = 5.3e-06) and globally (17.5% vs. 4.4%, OR 4.58, p = 1.5e-06; "
        "alpelisib OR 8.52; inavolisib p = 0.054 NS; capivasertib Pure DKA OR 0.76, p = 1.00 NS vs. DKA/HHNKS OR 7.39, "
        "p = 0.013 due to 7/8 non-ketotic HHNKS events), plus inavolisib + palbociclib vs. alpelisib + fulvestrant "
        "reporting trade-offs (neutropenia OR 4.50, stomatitis OR 2.04, broad rash/SCAR OR 0.16)."
    ),
    "figures/Figure3_PIK3CA_3D_Allosteric_and_Degrader_Map.png": (
        "Figure 3. 2.20–3.31 Å Heterodimer Dual-Subunit (p110α + p85α) Lysine Geometry and RDKit Physicochemical Space. "
        "(A) 160-point Shrake–Rupley side-chain SASA vs. exit-atom distance to lysine NZ amines (≤30 Å cutoff, dynamically "
        "loaded from tracked pik3ca_pdb_lysines.csv) across intact heterodimers PDB 26NH (RLY-2608 C38, 43.9% SASA), "
        "26OH (STX-478 N4, 17.6% SASA), and orthosteric 8TGD (inavolisib X3N C1, 56.4% SASA), revealing a dual-subunit "
        "allosteric ubiquitination hemisphere (p110α K944/K942/K1024/K1041 plus all n = 8 plotted p85α lysines in 26NH) "
        "versus zero p85α lysines within 30 Å of the ATP-site exit in heterodimer 8TGD. (B) RDKit exact TPSA vs. Crippen "
        "cLogP mapping clinical scaffolds and six programmatically CCD-verified PROTACs (BasN = 0), highlighting "
        "PIK3CA-PROTAC-3 (STX-CRBN; MW 814 Da, cLogP 3.77, TPSA 191 Å²) inside the low-cLogP bRo5 degrader zone."
    ),
    "figures/Figure4_PIK3CA_PROTAC_2D_Structures.png": (
        "Figure 4. RDKit-Validated 2D Chemical Structures of Clinical PI3Kα Inhibitors and Six Anchored PI3Kα PROTACs. "
        "(A) Top row depicts exact RCSB CCD structures for alpelisib (4JPS 1LT), inavolisib (8EXV X3N), RLY-2608 "
        "(26NH XUZ), and STX-478 (26OH ZWE). (B) Bottom three rows show Series 1 (RLY-2608 C38 CRBN/VHL), Series 2 "
        "(STX-478 N4 CRBN/VHL: N-alkylated PROTAC-3 and N-acylated non-IMiD VHL PROTAC-4), and Series 3 orthosteric "
        "controls programmatically verified at X3N C1 (PROTAC-5) and 1LT C6 trans-(2S,3S)-3-oxyprolinamide (PROTAC-6)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_PIK3CA_DepMap_and_GEO_Audit\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_PIK3CA_DepMap_and_GEO_Audit.png", 3.55),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_PIK3CA_Stratified_FAERS_Forest_Plot\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_PIK3CA_Stratified_FAERS_Forest_Plot.png", 3.70),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_PIK3CA_3D_Allosteric_and_Degrader_Map\.png</a>, and <strong>Figure 4</strong>, <a[^>]*>Figure4_PIK3CA_PROTAC_2D_Structures\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure3_PIK3CA_3D_Allosteric_and_Degrader_Map.png", 3.60),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    # Place Figure 4 cleanly after Section 4.1 (before Section 4.2) so Figure 3 + Section 4.1 fill Page 13 without a blank void
    marker = "<h3>4.2 Immediate Clinical Pharmacovigilance Actions"
    assert marker in html, "Missing Section 4.2 marker for Figure 4 placement"
    fig4_html = make_figure_html("figures/Figure4_PIK3CA_PROTAC_2D_Structures.png", 5.85)
    html = html.replace(marker, fig4_html + "\n" + marker, 1)
    return html


def postprocess_html(html: str) -> str:
    # Tag Page 1 metadata header paragraph (immediately after <h1>...</h1>) so keywords don't hyphenate
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)

    # Tag Table titles and numbered tables (keep Table 3 on its own clean page so Global FAERS banner never orphans)
    html = re.sub(r"<p>(<strong>Table 3\.)", r'<p class="table-title table-title-break">\1', html)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>\*Strict", r'<p class="table-footnote"><em>*Strict', html)

    idx = [0]
    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'
    html = re.sub(r"<table>", repl_tbl, html)

    # Prevent mid-CI wrapping inside Table 3 by wrapping every (lo–hi) CI in white-space:nowrap
    def fix_tbl3(m):
        block = m.group(0)
        block = re.sub(
            r"\((\d+\.\d+–\d+\.\d+)\)",
            r'<span class="ci-nowrap">(\1)</span>',
            block,
        )
        return block

    html = re.sub(r'<table class="tbl tbl-3">.*?</table>', fix_tbl3, html, flags=re.DOTALL)

    # Keep short <code> pills (<= 22 visible chars, not inside Table 4 SMILES) non-wrapping so minus signs & PMIDs never orphan
    def wrap_short_code(m):
        inner = m.group(1)
        if len(inner) <= 22 and " " not in inner.replace("\u00a0", ""):
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.56in 0.56in 0.62in 0.56in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.95pt;
  line-height: 1.41;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 13.4pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 8pt 0;
  padding-bottom: 6pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.9pt;
  color: #0f172a;
  margin: 11pt 0 5pt 0;
  padding-bottom: 2.5pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.5pt;
  color: #1e3a8a;
  margin: 8.5pt 0 3.5pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 5.8pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.44; }
p.table-title { margin: 8.5pt 0 3pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-title-break { break-before: page; page-break-before: always; margin-top: 0; }
p.table-footnote { font-size: 7.3pt; line-height: 1.32; color: #334155; text-align: left; hyphens: none; margin: -5pt 0 8pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 8.5pt 0; }
ul, ol { margin: 3pt 0 6.5pt 0; padding-left: 16pt; }
li { margin-bottom: 3pt; text-align: left; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.3pt;
  background: #f1f5f9;
  padding: 0.5pt 1.9pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
}
code.nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
}
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 4.5pt 0 9.5pt 0;
  font-size: 7.0pt;
  line-height: 1.26;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 3.4pt 3.6pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code { white-space: normal; }
table.tbl td {
  padding: 3.0pt 3.6pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }

/* Table 1: 5 columns */
table.tbl-1 th:nth-child(1) { width: 18%; }
table.tbl-1 th:nth-child(2) { width: 18%; }
table.tbl-1 th:nth-child(3) { width: 24%; }
table.tbl-1 th:nth-child(4) { width: 25%; }
table.tbl-1 th:nth-child(5) { width: 15%; }

/* Table 2: 7 columns (Gene + 6 GEO arms) */
table.tbl-2 { font-size: 6.65pt; }
table.tbl-2 th:nth-child(1) { width: 16.0%; }
table.tbl-2 th:nth-child(n+2) { width: 14.0%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; }

/* Table 3: 6 columns (Stratum/Drug + 5 AE clusters) */
table.tbl-3 { font-size: 6.5pt; }
table.tbl-3 th:nth-child(1) { width: 15.5%; }
table.tbl-3 th:nth-child(n+2) { width: 16.9%; }

/* Table 4: 10 columns (RDKit PROTACs + SMILES) */
table.tbl-4 { font-size: 5.85pt; line-height: 1.19; }
table.tbl-4 th, table.tbl-4 td { padding: 2.1pt 2.5pt; }
table.tbl-4 code { font-size: 5.1pt; padding: 0.2pt 0.8pt; white-space: normal; overflow-wrap: anywhere; }
table.tbl-4 td:nth-child(3) code { word-break: break-all; }
table.tbl-4 th:nth-child(1) { width: 12.6%; }
table.tbl-4 th:nth-child(2) { width: 11.4%; }
table.tbl-4 th:nth-child(3) { width: 24.6%; }
table.tbl-4 th:nth-child(4) { width: 6.6%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 5.2%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 6.4%; text-align: right; }
table.tbl-4 th:nth-child(7) { width: 4.2%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 4.0%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 4.6%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 20.4%; }
table.tbl-4 td:nth-child(2),
table.tbl-4 th:nth-child(n+4):nth-child(-n+9),
table.tbl-4 td:nth-child(n+4):nth-child(-n+9) { white-space: nowrap; }
table.tbl-4 td:nth-child(n+4):nth-child(-n+9) { text-align: right; }

figure.pub-fig {
  margin: 7pt 0 9pt 0;
  padding: 5pt 6pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { max-width: 100%; height: auto; display: block; margin: 0 auto 4pt auto; }
figure.pub-fig figcaption { font-size: 7.35pt; line-height: 1.32; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f"<title>PIK3CA Verified AI Target-Triage Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer", f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)
    print(f"Compiled PDF: {PDF_PATH} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
