# Validation-point literature search: notes (2026-12-24)

Companion to `validation_points.csv`. Literature only; PubMed MCP, Europe PMC REST (via WebFetch), PMC full text through the PubMed MCP tool. Generic client, no personal details sent.

## Papers actually read in full (PMC full text)
| Paper | PMCID | Used for |
|---|---|---|
| Welch 2020 J Clin Microbiol (doi:10.1128/JCM.01713-20) | PMC7587104 | Table 4: SARS-CoV-2, Tween 20 / Triton X-100 / SDS / NP-40, log10 reductions by concentration, contact time and matrix |
| Patterson 2020 J Infect Dis (doi:10.1093/infdis/jiaa507) | PMC7529010 | 0.5% SDS / Triton / NP-40 / Tween 20, 30 min; results are in Figures 2-3 only, so rows are text-level (complete vs none) |
| ACS Omega 2022 plasma inactivation (doi:10.1021/acsomega.2c02585) | PMC9301769 | TNBP/Triton S/D in plasma, 2 h, below plaque limit |
| Orthopox S/D, Transfusion 2022 (doi:10.1111/trf.17131) | PMC10087500 | Vaccinia log reductions, TX-100 S/D at 50% and 10% of process strength, 17 C |
| Farcet 2021 J Med Virol (doi:10.1002/jmv.26708) | PMC8247325 | Triton vs analogues: figure-only; qualitative rows only |
| AAV detergent harvest, Mol Ther Methods Clin Dev 2015 (doi:10.1038/mtm.2015.24) | PMC4502676 | Non-enveloped capsid: 0.5% Triton, 37 C, 1 h, vg yield fold-changes |
| Surfactant-induced hemolysis, Cells 2025 (doi:10.3390/cells14070469) | PMC11987960 | Triton and SDS hemolysis onset/lag vs concentration (ppm) |
| DRM microdomains vs temperature, PLoS One 2015 (doi:10.1371/journal.pone.0132696) | PMC4493071 | AFM microdomain area/height vs temperature after Triton isolation |

Licence column: Europe PMC returned only an open-access flag, never a licence string; the actual licence text was not seen for any paper. Check before redistributing any table.

## Searches run
1. PubMed MCP: Patterson 2020 title; Welch 2020 title; Schuck 2003 title (found, PMID 12721375).
2. PubMed MCP free-text topic queries (hemolysis + Triton + HC50; AAV lysis + capsid recovery; Rsat/Rsol + cholesterol + sphingomyelin; Triton + log reduction + contact time; SARS-CoV-2 + Triton + lysis buffer; murine norovirus + detergent + Triton; parvovirus + non-enveloped + detergent; hemolytic activity + polysorbate + Triton): all returned 0 hits. This PubMed wrapper ANDs every expanded synonym, so long queries fail; this is a tool limit, not evidence of absence.
3. PubMed MCP "Triton X-100 liposome solubilization cholesterol sphingomyelin": 9 hits, 8 inspected (Europe PMC metadata); one useful (PMID 25517149).
4. Europe PMC REST (about 14 queries), title/abstract-field combinations for: hemolysis + surfactant; AAV + lysis/detergent; non-enveloped + detergent; solubilization + vesicles; detergent-resistant membranes; solvent/detergent + virus; Triton + SARS-CoV-2 + inactivation; norovirus + detergent.
5. Europe PMC metadata (core) for PMIDs 12721375, 37442532, 39894382, 22098740, 19647740 (abstract digests, tagged SUMMARY).

## Walls hit
- Schuck 2003 PNAS (PMID 12721375, doi:10.1073/pnas.0631579100): Europe PMC flags it not open access; abstract digest has no numbers. Not read; not entered.
- Biophys J 2014 (PMC4269766): PMC returned abstract only, no full text. The temperature-solubilization diagrams (the most relevant 4 vs 37 C solubilisation data found) were therefore not read; rows are ABSTRACT, qualitative.
- Chem Phys Lipids 2023 and 2025 (PMIDs 37442532, 39894382): not open access; digest only.
- One WebFetch query naming several pathogen species with several detergents was refused by the fetch tool's model (content filter). I did not retry that wording or work around it; used narrower queries instead.
- No paywall was bypassed, no mirror sought.

## Not found by <query> (not the same as absent)
- Brown and London 1998 (cholesterol/SM-dependent Triton resistance at 4 vs 37 C): not retrieved; a 1998 review, not searched by title in this budget.
- Horowitz S/D plasma virus inactivation primary papers: not found by Europe PMC title search "solvent/detergent virus inactivation" OA-only (found only the vaccinia and Nereid papers by the Takeda group); Horowitz originals are likely not open access.
- Darnell 2004 (SARS-CoV): not searched by title; not found by the SARS-CoV-2 queries.
- HIV, influenza, HSV, VSV detergent log-reduction data: not found by my queries (PubMed wrapper returned 0; one Europe PMC attempt was blocked by the filter above). Gap, not evidence of absence.
- Non-enveloped virus detergent resistance (poliovirus, adenovirus, parvovirus, murine norovirus): "not found by" Europe PMC OA title and abstract queries for norovirus/poliovirus/parvovirus + detergent (only a chlorine dioxide + surfactant disinfectant paper, PMC11367254, and unrelated hits). That paper was not read. AAV is the only non-enveloped system with an entered point, and it is yield retention, not a capsid-integrity assay.
- Hemolysis HC50 tables for Tween 20/80, deoxycholate, CHAPS, octyl glucoside, digitonin: not found by Europe PMC OA queries (zero hits when 4+ terms ANDed). Candidates seen but unread: PMC9917735 (hemolysis assay optimisation, 2023), PMC9824401 (arginine-phenylalanine surfactants, hemolysis).
- Rsat/Rsol (effective detergent:lipid ratios) for cholesterol/SM vesicles: 0 OA hits for Rsat/Rsol/turbidity + cholesterol queries. The Lichtenberg-type tables are in paywalled or older papers not reached.
- Zenodo, Figshare, bioRxiv searches were NOT run in this budget (about 45 calls). Unsearched, not negative.

## Caveats for model users
- "Derived" log10 reductions in PATT_* and SD_PLASMA_01 are my arithmetic from stated start titre and assay limit; the authors state "complete inactivation" only.
- Most virus log10 values are lower bounds (>=) set by the assay limit; do not fit them as exact points.
- Detergent units differ (% v/v, % w/w, ppm, mol ratio). Triton and mixtures with TNBP/polysorbate 80 are not single-detergent data.
- Hemolysis data are onset/lag times at stated ppm, not % lysis curves; hematocrit was 0.05-0.07% so detergent:cell ratio differs from typical assays. Temperature was not stated in the text read.
- DRM_AFM rows measure domains in membranes already isolated with Triton at 4 C. They are not a detergent-solubilisation dose-response.
- The AAV capsid-retention claim is inferred from yield, a denatured gel, and transduction; no intact-capsid assay was reported.
