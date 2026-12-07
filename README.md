# PIK3CA Verified AI Target-Triage

Reproducible computational oncology, breast-cancer-stratified pharmacovigilance, and 3D cryo-EM/crystal structure-guided allosteric PROTAC audit for ***PIK3CA*** (`ENSG00000121879`, UniProt `P42336`, p110α) in HR+/HER2− breast cancer.

**Author:** Jacob M. Bailey (`Independent Researcher`) — [ORCID 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)  
**Preprint:** [`PIK3CA_Verified_AI_Target_Triage_Preprint.pdf`](PIK3CA_Verified_AI_Target_Triage_Preprint.pdf) ([Markdown source](PIK3CA_Verified_AI_Target_Triage_Preprint.md))

---

## Key Empirical Findings

1. **Foundation-Model Audit vs. 90 Human Breast Cancer RNA-Seq Profiles (`GSE255765`, `GSE345875`, `GSE207514`) & Broad DepMap (`N = 1,208`):**
   * Refuted a systematic `CellGemma` (`pratikgx/cellgemma-e4b-MLX-8bit`) sign-inversion hallucination predicting `-ERBB3`, `-FOXO3`, `-PIK3CA`, and `-PTEN` mRNA collapse across 7–9/9 runs; empirical breast cancer RNA-seq proved compensatory `ERBB3` (`+0.52` to `+0.89*`), `FOXO1/3` (`+0.48*` to `+1.04***`), `INSR` (`+0.59**` to `+1.15***`), and `PTEN` (`+0.33*` to `+0.62***`) upregulation across all three cohorts.
   * Validated FOXO negative-regulator induction (`PIK3IP1 +1.04*` to `+2.74`, `TXNIP +0.87*` to `+2.46`) and deep *de novo* lipogenesis collapse (`SCD -0.85*` to `-2.15***`, `ACLY -0.39*` to `-0.71***`).
   * Demonstrated why the **INAVO120-class triplet** (`palbociclib + giredestrant + inavolisib`) crushes `MKI67` (`-2.42***`), `CCND1` (`-1.45***`), `PGR` (`-3.22***`), and `PIM1` (`-1.02***`) yet leaves `INSR` (`+1.15***`), `ERBB3` (`+0.89*`), and `MCL1` (`+0.35**`) elevated—matching Broad DepMap breast *PIK3CA*-dependent dominance (`N = 29/53`) of `CCND1` (`96.6%`), `CDK4` (`86.2%` vs. `CDK6` `20.7%`), and `MCL1` (`75.9%`, `r = +0.352` vs. `BCL2` `0.0%`), alongside top lineage correlations `ERBB2` (`r = +0.735`), `FOXA1` (`r = +0.664`), and `ERBB3` (`r = +0.623`).
2. **Strictly Breast-Cancer-Stratified OpenFDA FAERS (`N = 325,567`) & Active-Comparator SGLT2i DKA DDIs:**
   * **SGLT2i + PI3Kα/AKT Ketoacidosis Crisis:** Co-reporting SGLT2 inhibitors vs. **metformin-only** increased DKA odds **6.04-fold** (`23.36%` [32/137] vs. `4.81%` [26/541], Fisher `p = 5.79 × 10⁻¹⁰`; alpelisib `21.25%` vs. `3.09%`, `OR = 8.47`, `p = 1.29 × 10⁻⁷`; capivasertib `19.51%` vs. `3.17%`, `OR = 7.39`, `p = 0.013`; inavolisib `41.18%` [7/17] vs. `19.30%` [11/57]), despite **zero SGLT2i DKA warnings in Section 7** of the 2026 `Itovebi`, `Piqray`, or `Truqap` FDA labels.
   * **Capivasertib SCAR & Rapid-Onset Fatal DKA:** Capivasertib led breast-cancer `SCAR_Only` (`4.74%`, `89/1,877`, `ROR 24.59 [19.61–30.83]`; `82` erythema multiforme, `18` SJS globally) and carried `30.6%` (`37/121`) global DKA fatality with rapid `11.0`-day median onset.
   * **INAVO120 vs. SOLAR-1 Regimen Trade-Off:** `Inavolisib + Palbociclib` (`N = 426`) vs. `Alpelisib + Fulvestrant` (`N = 1,405`) showed `4.50×` higher neutropenia (`p = 1.44 × 10⁻¹⁴`) and `2.04×` higher stomatitis (`p = 2.57 × 10⁻⁴`), `84%` lower rash/SCAR (`OR = 0.16`, `p = 5.48 × 10⁻¹⁷`; `0` inavolisib SCAR cases), and equivalent hyperglycemia/DKA.
3. **2.20–3.31 Å Cryo-EM/Crystal Allosteric SASA & RDKit Insulin-Sparing PROTACs:**
   * Quantified complete ATP-site (`V851`/`Q859`) vs. cryptic allosteric (`L911`/`F937`/`D1018`) orthogonality across `11` ligand sites (`4JPS`, `7PG6`, `8EXV`, `26NH`, `9XW2`, `9XVY`, `26OH`, `9XW8`, `8TGD`, `9XW5`) and uncovered **`p85α` (`PIK3R1`) regulatory capping** separating `RLY-2608` (`26NH` `C38` `43.9%` heterodimer SASA) from `STX-478` (`26OH` `N4` `17.6%`, sole solvent-exposed atom).
   * Mapped a dual-subunit allosteric ubiquitination zone (`8–14` `p110α` lysines plus `3–8` `p85α` lysines vs. `0` `p85α` lysines near the ATP site) and validated six zero-basic-amine (`BasN = 0`) PROTACs led by **`PIK3CA-PROTAC-3` (`STX-CRBN`, `MW 813.74 Da`, `cLogP 3.77`, `TPSA 191.3 Å²`)** and Palbo-compatible VHL leads **`PIK3CA-PROTAC-4`/`2`**.

---

## Repository Contents & Reproducibility

| Script | Output Dataset / Figure | Purpose |
|---|---|---|
| [`depmap_pik3ca_analysis.py`](depmap_pik3ca_analysis.py) | [`depmap_pik3ca_codependencies.csv`](depmap_pik3ca_codependencies.csv) | Broad DepMap CRISPR essentiality (`N = 1,208`; `29` breast *PIK3CA*-dep lines) |
| [`geo_pik3ca_audit.py`](geo_pik3ca_audit.py) | [`geo_pik3ca_audit_results.csv`](geo_pik3ca_audit_results.csv) | 3-cohort human breast cancer bulk RNA-seq audit (`90` profiles) |
| [`faers_pik3ca_analysis.py`](faers_pik3ca_analysis.py) | [`faers_pik3ca_results.csv`](faers_pik3ca_results.csv) | Global & breast-cancer FAERS disproportionality, Fisher DDIs, case severity & 2026 labels |
| [`pdb_pik3ca_structure_sasa.py`](pdb_pik3ca_structure_sasa.py) | [`pik3ca_pdb_sasa_summary.csv`](pik3ca_pdb_sasa_summary.csv) | `2.20–3.31 Å` atomic contacts & 160-pt Shrake–Rupley SASA (`p110α` + `p85α`) |
| [`validate_pik3ca_protacs_rdkit.py`](validate_pik3ca_protacs_rdkit.py) | [`pik3ca_protac_candidates.csv`](pik3ca_protac_candidates.csv), `figures/Figure4_PIK3CA_PROTAC_2D_Structures.png` | Exact CCD SMILES & 6 RDKit-validated PROTACs + 2D grid |
| [`make_pik3ca_figures.py`](make_pik3ca_figures.py) | `figures/Figure1..3.png` | 300-DPI publication figures dynamically loaded from verified CSVs |
| [`build_pdf.py`](build_pdf.py) | [`PIK3CA_Verified_AI_Target_Triage_Preprint.pdf`](PIK3CA_Verified_AI_Target_Triage_Preprint.pdf) | Headless Chrome HTML-to-PDF typeset preprint compiler |

### Quick Re-Run (Python 3.12 via `uv`)

```bash
uv run --python 3.12 --with requests python depmap_pik3ca_analysis.py
uv run --python 3.12 --with pandas --with numpy --with scipy python geo_pik3ca_audit.py
uv run --python 3.12 --with scipy python faers_pik3ca_analysis.py
uv run --python 3.12 python pdb_pik3ca_structure_sasa.py
uv run --python 3.12 --with rdkit --with pillow python validate_pik3ca_protacs_rdkit.py
uv run --python 3.12 --with matplotlib --with numpy python make_pik3ca_figures.py
uv run --python 3.12 --with markdown python build_pdf.py
```

## License

MIT License — Copyright (c) 2026 Jacob M. Bailey. See [`LICENSE`](LICENSE).
