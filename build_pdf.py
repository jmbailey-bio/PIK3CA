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
        "(A) Broad DepMap CRISPR essentiality rates (geneEffect < -0.5), median scores, and breast Pearson r across "
        "N = 29 breast PIK3CA-dependent lines (out of 53 breast lines; 1,208 total) highlight CCND1 (96.6%), CDK4 (86.2% "
        "vs. CDK6 20.7%), and MCL1 (75.9% vs. BCL2 0.0%) alongside top lineage correlations ERBB2 (r=+0.735), FOXA1 "
        "(r=+0.664), and ERBB3 (r=+0.623). (B) Empirical log2FC heatmap across 90 analyzed human breast cancer profiles "
        "(GSE255765 MCF-7 E545K, GSE345875 SUM159 H1047L, GSE207514 T47D H1047R) refuting CellGemma's -ERBB3/-FOXO3/"
        "-PIK3CA/-PTEN hallucination while confirming INAVO120-triplet MKI67/CCND1/PGR/SCD collapse alongside persistent "
        "INSR (+1.15***), ERBB3 (+0.89*), and MCL1 (+0.35**) elevation."
    ),
    "figures/Figure2_PIK3CA_Stratified_FAERS_Forest_Plot.png": (
        "Figure 2. Strictly Breast-Cancer-Stratified OpenFDA FAERS Active Comparators and Real-World SGLT2i DKA DDIs. "
        "(A) Breast-cancer-only (N = 325,567) Primary Suspect ROR (95% CI, log scale) across HR+/HER2- therapies showing "
        "inavolisib leading hyperglycemia (45.9%, ROR 48.95) and DKA (6.4%, ROR 44.43) alongside capivasertib's #1 SCAR "
        "signal (4.7%, ROR 24.59; 82 erythema multiforme, 18 SJS) and 30.6% global DKA fatality. (B) Exact two-sided "
        "Fisher's exact real-world DDIs proving a 6.04-fold DKA surge with PI3K/AKT + SGLT2i vs. metformin-only "
        "(23.4% vs. 4.8%, p=5.8e-10; alpelisib OR 8.47, p=1.3e-7; capivasertib OR 7.39, p=0.013) plus INAVO120 "
        "(inavolisib+palbociclib) vs. SOLAR-1 (alpelisib+fulvestrant) toxicity trade-offs (neutropenia OR 4.50, "
        "stomatitis OR 2.04, rash/SCAR OR 0.16)."
    ),
    "figures/Figure3_PIK3CA_3D_Allosteric_and_Degrader_Map.png": (
        "Figure 3. 2.20–3.31 Å Dual-Subunit (p110α + p85α) Ubiquitination Geometry and RDKit Physicochemical Space. "
        "(A) 160-point Shrake–Rupley side-chain SASA vs. exit-atom distance to lysine NZ amines across heterodimer "
        "cryo-EM PDB 26NH (RLY-2608 C38, 43.9% SASA), 26OH (STX-478 N4, 17.6% SASA), and orthosteric 8EXV (inavolisib "
        "C1, 53.7% SASA), revealing a dual-subunit allosteric ubiquitination corridor (p110α K944/K942/K1024/K1041 plus "
        "p85α K363/K593/K447) absent from ATP-site binders (0 p85α lysines). (B) RDKit exact TPSA vs. Crippen cLogP "
        "mapping the portal-vs.-permeability trade-off, highlighting PIK3CA-PROTAC-3 (STX-CRBN; MW 814 Da, cLogP 3.77, "
        "TPSA 191 Å², BasN=0) inside the optimal oral insulin-sparing bRo5 degrader zone."
    ),
    "figures/Figure4_PIK3CA_PROTAC_2D_Structures.png": (
        "Figure 4. RDKit-Validated 2D Chemical Structures of Clinical PI3Kα Inhibitors and Six Anchored PI3Kα PROTACs. "
        "(A) Top row depicts exact RCSB CCD structures for alpelisib (4JPS 1LT), inavolisib (8EXV X3N), RLY-2608 "
        "(26NH XUZ), and STX-478 (26OH ZWE). (B) Bottom three rows show Series 1 (RLY-2608 C38 triazolopyridine CRBN/VHL), "
        "Series 2 (STX-478 N4 2-aminopyrimidine CRBN/VHL; oral lead PROTAC-3 and Palbo-safe PROTAC-4), and Series 3 "
        "(orthosteric inavolisib/alpelisib controls)."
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
            make_figure_html("figures/Figure1_PIK3CA_DepMap_and_GEO_Audit.png", 3.5),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_PIK3CA_Stratified_FAERS_Forest_Plot\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_PIK3CA_Stratified_FAERS_Forest_Plot.png", 3.65),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"

    fig34 = (
        make_figure_html("figures/Figure3_PIK3CA_3D_Allosteric_and_Degrader_Map.png", 2.75)
        + "\n"
        + make_figure_html("figures/Figure4_PIK3CA_PROTAC_2D_Structures.png", 5.85)
    )
    marker = "<h2>4. Discussion</h2>"
    assert marker in html, "Missing Section 4 Discussion marker"
    return html.replace(marker, fig34 + "\n" + marker, 1)


def tag_tables(html: str) -> str:
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    idx = [0]

    def repl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    return re.sub(r"<table>", repl, html)


CSS = """
@page {
  size: letter;
  margin: 0.58in 0.58in 0.64in 0.58in;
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
  font-size: 9.0pt;
  line-height: 1.42;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 13.6pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 8pt 0;
  padding-bottom: 6pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 11.0pt;
  color: #0f172a;
  margin: 12pt 0 5pt 0;
  padding-bottom: 2.5pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.6pt;
  color: #1e3a8a;
  margin: 9pt 0 4pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 6pt 0; text-align: justify; hyphens: auto; }
p.table-title { margin: 9pt 0 3pt 0; break-after: avoid; page-break-after: avoid; text-align: left; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 9pt 0; }
ul, ol { margin: 3pt 0 7pt 0; padding-left: 16pt; }
li { margin-bottom: 3pt; text-align: left; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.4pt;
  background: #f1f5f9;
  padding: 0.5pt 2.0pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
}
a { color: #1d4ed8; text-decoration: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 5pt 0 10pt 0;
  font-size: 7.1pt;
  line-height: 1.27;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 3.6pt 3.8pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
}
table.tbl td {
  padding: 3.1pt 3.8pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }

/* Table 1: 5 columns */
table.tbl-1 th:nth-child(1) { width: 18%; }
table.tbl-1 th:nth-child(2) { width: 19%; }
table.tbl-1 th:nth-child(3) { width: 24%; }
table.tbl-1 th:nth-child(4) { width: 24%; }
table.tbl-1 th:nth-child(5) { width: 15%; }

/* Table 2: 7 columns (Gene + 6 GEO arms) */
table.tbl-2 { font-size: 6.7pt; }
table.tbl-2 th:nth-child(1) { width: 16.0%; }
table.tbl-2 th:nth-child(n+2) { width: 14.0%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; }

/* Table 3: 6 columns (Stratum/Drug + 5 AE clusters) */
table.tbl-3 { font-size: 6.6pt; }
table.tbl-3 th:nth-child(1) { width: 16.0%; }
table.tbl-3 th:nth-child(n+2) { width: 16.8%; }

/* Table 4: 10 columns (RDKit PROTACs + SMILES) */
table.tbl-4 { font-size: 5.9pt; line-height: 1.20; }
table.tbl-4 th, table.tbl-4 td { padding: 2.3pt 2.6pt; }
table.tbl-4 code { font-size: 5.2pt; padding: 0.25pt 0.9pt; }
table.tbl-4 td:nth-child(3) code { word-break: break-all; }
table.tbl-4 th:nth-child(1) { width: 12.6%; }
table.tbl-4 th:nth-child(2) { width: 11.8%; }
table.tbl-4 th:nth-child(3) { width: 24.4%; }
table.tbl-4 th:nth-child(4) { width: 6.8%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 5.4%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 6.6%; text-align: right; }
table.tbl-4 th:nth-child(7) { width: 4.4%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 4.2%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 4.8%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 19.0%; }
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
figure.pub-fig figcaption { font-size: 7.4pt; line-height: 1.32; color: #334155; text-align: left; }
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
    body = tag_tables(body)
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
