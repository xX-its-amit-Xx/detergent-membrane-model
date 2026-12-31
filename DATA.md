# DATA.md: every source, its terms, and how it was read

Rules: literature only; public sources only; every number from a paper carries a **read method**:
`FULL` (the passage was read in the open full text), `ABSTRACT` (only the abstract was read), `SUMMARY` (a model's
digest of a page: not quoted as verbatim), `NOT READ` (recalled, unverified; never used as evidence), and
`PRIOR-estimate` (a range chosen by the author from textbook-level knowledge, **not matched to a quoted passage**).
No source here was copied wholesale; the repository carries small extracted numbers with citations. **Licences are NOT CHECKED for any paper** (the column `license_of_source` says so on every row). Licence text
was not seen for any of the papers (Europe PMC returned only an open-access flag), so **check each paper's licence
before redistributing any table**; the extracted values are facts with citation, not reproduced text.

## Where the data is (and where we looked)
| Where | What it holds | Terms | Fetched? |
|---|---|---|---|
| PubMed Central (via Europe PMC REST, NCBI efetch, the PubMed tool) | open-access full text of the papers below | per-paper (open-access flag only seen) | yes, 11 papers, numbers extracted by script/grep, generic client name |
| Welch et al. 2020 *J Clin Microbiol* (doi:10.1128/JCM.01713-20, PMC7587104) | SARS-CoV-2 inactivation by Tween 20, Triton X-100, SDS, NP-40 (Table 4) | open access | yes, FULL; Table 4 re-read by the author against `validation_points.csv` (all 16 rows used) |
| Patterson et al. 2020 *J Infect Dis* (doi:10.1093/infdis/jiaa507, PMC7529010) | same four detergents at 0.5 %, 30 min; results only in figures, text says complete inactivation (3 detergents) or none (Tween 20) | open access | yes, FULL (text-level rows) |
| Gerl et al. 2012 *J Cell Biol* (doi:10.1083/jcb.201108175) | lipidome of influenza virion vs MDCK apical membrane | open access | yes, FULL |
| Brugger et al. 2006 *PNAS* (doi:10.1073/pnas.0511136103) | lipidome of HIV-1 vs MT-4 cells | open access | yes, FULL |
| Merz 2011, Lorent 2020, Tyrrell 2025 (preprint), Chan 2008 | HCV, erythrocyte, SARS-CoV-2 lipids; HIV (abstract only) | open access / preprint | yes; only used in `data/lit/lipid_compositions.csv`, not in the model |
| AAV, adenovirus detergent papers, hemolysis (Cells 2025), DRM and liposome papers | qualitative support, hemolysis onset | open access | yes; hemolysis onset used as an uncalibrated structure check |
| Detergent physical constants | 20 rows with text read (CMC of deoxycholate, Triton X-100 in buffer, octyl glucoside; three Rubingh beta values quoted second-hand; DDM Rsat/Rsol) | open access | yes; `data/lit/detergent_params.csv` (24 further rows are `NOT READ` placeholders and are never used) |
| Lichtenberg, Ahyayauch & Goni 2013 *Biophys J* (PMC3714928) | the standard Rsat/Rsol review | open access flag but **full text not downloadable** (publisher stub) | abstract only |
| Schuck 2003 *PNAS*, le Maire 2000, Holland & Rubingh 1983, Heerklotz 2008 | detergent resistance, protein-detergent, mixed micelle theory | paywalled / closed | **not opened** (wall respected, no mirror sought) |
| Zenodo, Figshare, bioRxiv, Dryad, OSF | any deposited detergent/lysis dataset | open | **not searched** by this build (listed as unsearched, not as negative) |
| Hugging Face, Kaggle, GitHub | any dataset of Rsat/Rsol/CMC | open | not searched |
| Hemolysis HC50 tables (Tween, deoxycholate, CHAPS, octyl glucoside, digitonin) | | | **not found by** Europe PMC open-access queries with 4+ ANDed terms; candidates (PMC9917735, PMC9824401) seen, unread |
| Rsat/Rsol for cholesterol/sphingomyelin vesicles | | | **not found by** Europe PMC open-access queries on Rsat/Rsol + cholesterol, turbidity + cholesterol (0 hits); the numbers are in paywalled/older papers |
| HIV, influenza, HSV, VSV detergent log-reduction data | | | **not found by** the queries run (one query was refused by the fetch tool's filter and was not retried in that wording) |
| Non-enveloped virus detergent resistance (poliovirus, adenovirus, parvovirus, norovirus) | | | **not found by** Europe PMC open-access title/abstract queries; only AAV/adenovirus lysis papers (yield and activity, no capsid-integrity assay) |

"Not found by X" is exactly that: the named query returned nothing, which is not evidence that no such data exists.

## Files
* `data/lit/validation_points.csv` (40 rows: FULL 37, ABSTRACT 2, SUMMARY 1) and `validation_NOTES.md`: experiment
  points; fields include units as printed (% v/v, ppm, mol ratio). Only the 16 Welch and 4 Patterson rows enter code.
* `data/lit/lipid_compositions.csv` (42 rows) and `lipid_compositions_NOTES.md`; the 4 rows used by the model are
  derived in `data/compositions.csv` with the arithmetic written out.
* `data/lit/detergent_params.csv` (44 rows; 15 FULL, 5 ABSTRACT, 24 NOT READ) and `detergent_params_NOTES.md`.
* `data/priors/detergents.csv`, `beta_classes.csv`, `membrane_priors.csv`, `assay_priors.csv` (matrix sinks, red-cell lipid, densities: previously hard-coded in `validation.py`, all author choices): the ranges the Monte Carlo draws from. All
  rows are `PRIOR-estimate`, with the origin column noting where a read value falls inside the range.
  **This is the model's biggest limitation: these are author-estimated prior ranges, not literature ranges; 2 of 132 contain a value read in a paper without caveat, 1 more under an uncertain passage assignment, and 3 paper values lie outside the ranges (`docs/PRIORS.md`, regenerated by `scripts/prior_provenance.py`).** The sensitivity
  analysis (`results/tables/sobol_family_*.csv`) says which ranges matter most, i.e. where reading the primary papers
  would pay off first.

## Spot checks the author did
* Welch Table 4 was re-fetched and compared to the CSV for the Tween 20, Triton X-100, SDS and NP-40 rows: all agree
  (concentrations are volume/volume; SDS is treated as w/v in our unit conversion, an assumption).
* Unit conversion: 0.1 % v/v Triton X-100 = 1.065 g/L / 647 g/mol = 1.65 mM (tested).

* Licences: only the Europe PMC open-access flag was checked for each paper; licence text was not seen. `data/lit/*.csv` hold facts and short quote fields with attribution. One row (LIPO_CPL2023_01 in `validation_points.csv`) came from a model's digest of a non-open paper (read method SUMMARY) and is **not used** by any script.

* `data/priors/sourced_checks.csv` (2026-12-25): CMC and beta values read in open full text via Europe PMC (read method UNVERIFIED-FULL, by a sub-agent, passages not re-read by the author; licence text not checked). **Not found by** Europe PMC open-access queries: Rsat/Rsol effective ratios, beta for SDS/Triton or Triton/Tween, hemolysis HC50 (Triton, SDS), CMC for NP-40, digitonin, sarkosyl, octyl glucoside.

## Nothing proprietary
No file here comes from an employer or any private source. See `HELD-BACK.md`.
