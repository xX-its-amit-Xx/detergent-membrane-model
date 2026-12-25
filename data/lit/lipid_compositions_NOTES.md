# lipid_compositions NOTES (2026-12-24)

Method: Europe PMC REST search (generic client name) to find PMCIDs; full text of PMC open-access pages downloaded with curl and grepped locally, so numbers in the CSV were seen in the text. PubMed MCP search was used but its title queries mostly returned 0 hits. No paywall was bypassed.

## Read-method caveats
- FULL = number or quote seen in downloaded text (Gerl, Bruegger, Merz, Lorent, Tyrrell, the three detergent papers). For the three detergent papers I read the abstract and grepped passages, not the whole paper; no lipid numbers are involved.
- Chan 2008 is ABSTRACT: PMC page was fetched but I only inspected the abstract and methods text; its composition data are in figures.
- Tyrrell 2025 is a bioRxiv PREPRINT (not peer reviewed). Host-cell (AAT) lipid composition not extracted.
- Gerl: per-class values for PE, PE O-, PS, PI are only in Fig 2A bars; not in prose, so left blank. Denominators differ: "all apical lipids" (45% chol) vs "membrane lipids excluding storage" (Fig 2 legend).
- Brugger: host Table 1 is mol% of total phosphate, virus is mol% of total phospholipids quantified. Host MT-4 is a T-cell line, not an epithelial plasma membrane; Brugger's host is whole cell, not PM. Chan 2008 says virus resembles host PM, not whole cell.
- Merz HCV: lipoprotein-like virion (44 mol% cholesteryl ester); not a typical envelope; basis includes CE, TAG not measured.
- Lorent: RBC only; per-class totals per leaflet are in Fig 1A/2A, not prose.

## Key enrichments (see CSV)
HIV-1 vs MT-4: chol:PL 0.83 vs 0.39; SM+DHSM 33.1 vs 10.4 of PL; PS 15.5 vs 7.4; PC 16 vs 43. Influenza vs MDCK apical membrane: sterol ~52 vs ~45 mol%; SM/sphingolipids 18.5 vs 13.7; PC <2; PS/PE/PE O- dominate GPLs. SARS-CoV-2 chol:PL 0.53 lab, 2.4 clinical isolates (preprint).

## Not found by <query> (not "does not exist")
- Aloia 1993 HIV lipid: not found by Europe PMC `AUTH:Aloia AND TITLE:lipid AND TITLE:HIV` (0 hits); not read.
- van Genderen 1995 SFV lipid composition: not found by Europe PMC `TITLE:"lipid composition" AND TITLE:"Semliki Forest"` and `AUTH:"van Genderen" AND TITLE:Semliki` (0 relevant). Only second-hand via Merz 2011 discussion. A title-only search may miss it (older Virology paper, probably paywalled/no PMC).
- Vesicular stomatitis virus lipid composition primary paper: one 1980 JBC hit (PMID 6249809, "Alteration of the membrane lipid composition and infectivity of VSV by growth...") appeared in the search; NOT read, no numbers taken.
- Plasma membrane lipid composition for HEK293, CHO, Vero: not found by Europe PMC title queries for "lipid composition" + cell line + "plasma membrane" and "lipidome" + cell line (0 hits). Only MDCK (Gerl), Huh7.5 whole cell (Merz), MT-4 whole cell (Brugger), RBC PM (Lorent) captured. Caveat: title-only searches would miss papers whose supplements hold this.
- Chan 2008 numeric values and Gerl Fig 2A class values: in figures; not extractable from text.
- Cholesterol/PS/PI outer-vs-inner leaflet for nucleated cells: none captured (Lorent is RBC; cholesterol leaflet distribution stated as controversial there).
- Herpes, vaccinia, VSV, rabies etc. lipidomes: not searched beyond the one combined query (HCV hits only useful).
- Detergent vs capsid: no paper found that tests deoxycholate on AAV/Ad capsids or reports capsid disassembly doses; the found papers show only that 0.1-0.5% Triton X-100, Tween 20, or polysorbate 20 lysis is compatible with recovering infectious/functional vectors.

## Walls
No paywall/login/bot check hit in the final path. Europe PMC fullTextXML returned HTTP 500 for PMC1413831 (Brugger); used pmc.ncbi.nlm.nih.gov HTML instead (open). WebFetch digests of PMC3265945 were used only to pick targets; all CSV numbers were re-verified by grep of the downloaded text. Not checked: robots/AI-use notices on pmc.ncbi.nlm.nih.gov and biorxiv.org pages (read as human-readable open pages for the author's own use).
