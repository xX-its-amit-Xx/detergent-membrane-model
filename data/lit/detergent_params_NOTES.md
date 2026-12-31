# Detergent parameters: notes on walls and empty searches (2026-12-24)

Client: generic "lit-research-client" via Europe PMC REST, NCBI efetch (PMC) and the PubMed tool. No personal details sent.

## Walls hit
- Lichtenberg, Ahyayauch, Goni 2013, Biophys J 105:289 (doi:10.1016/j.bpj.2013.06.007, PMC3714928): PMC full text not downloadable. Europe PMC fullTextXML returned HTTP 500; NCBI efetch returned only a stub with "The publisher of this article does not allow downloading of the full text in XML form." Abstract only (no numbers). Not worked around.
- Same stub for Lambert 1998 (PMC1302571), Opatowski 1997 (PMC1181044, PMC1181045): abstracts only, hence ABSTRACT rows.
- Paywalled/closed, not opened: le Maire, Champeil, Moller 2000 BBA; Heerklotz 2008 Q Rev Biophys (doi:10.1017/s0033583508004721); Heerklotz & Seelig 2000 BBA (doi:10.1016/s0304-4157(00)00009-5); Holland & Rubingh 1983; Biophys Chem 2026 "SDS protein interactions" (doi:10.1016/j.bpc.2025.107534); Opatowski/Lichtenberg BBA 2013 review not located in open form.
- NCBI efetch rate-limited once (limit 3/s) on the last call of a 4-call burst; no retry needed.

## Searches that found nothing (worded "not found by <query>")
- Rsat/Rsol for Triton X-100, OG, CHAPS, deoxycholate with PC, cholesterol or SM: not found by Europe PMC queries `"Rsat" AND "Rsol" AND "Triton X-100" AND "phosphatidylcholine"` and the CHAPS/octyl glucoside/deoxycholate variant, nor by PubMed `solubilization phosphatidylcholine liposomes Triton X-100 ... Rsat Rsol` (0 hits; query too many AND terms). Only the DDM paper (abstract) turned up. Matches that Europe PMC returned were irrelevant protocol papers that merely mention detergents.
- Cholesterol/sphingomyelin-dependent Rsat/Rsol: not found by `ABSTRACT:(detergent AND lipid AND solubilization AND (cholesterol OR sphingomyelin) AND ...) AND OPEN_ACCESS:y`.
- Corrin-Harkins slope for SDS vs NaCl: not found by `"Corrin-Harkins" OR (CMC AND SDS AND counterion AND ionic strength AND slope)`; only a qualitative SDS salt-ordering was read (RSC Adv 2026).
- SDS-protein binding 1.4 g/g and monomer concentration: not found by PubMed `SDS protein binding 1.4 g/g denaturation monomer concentration` nor by Europe PMC open-access abstract search on SDS+protein+binding isotherm (one proteomics paper, irrelevant).
- Tween 20 CMC / mixed micelles with Triton: not found by `ABSTRACT:(Tween AND "Triton X-100" AND "mixed micelles" AND "critical micelle concentration") AND OPEN_ACCESS:y`.
- Sarkosyl and digitonin CMC/aggregation: not found by Europe PMC abstract queries (no open paper with numbers).
- HLB values (any detergent): not found by an open-access query combining aggregation number, HLB and the listed detergents; PeerJ 2025 review (PMC11974516) discusses HLB qualitatively with no numbers.
- Aggregation numbers for Triton X-100 (open full text): not found by `TITLE:("Triton X-100") AND ABSTRACT:(CMC OR aggregation number) AND OPEN_ACCESS:y`; a 2026 Small Sci paper mentions an aggregation number for Tyloxapol by SANS but it is not Triton's.

## Caveats
- Beta values for SDS/Triton and Triton/cationic and Tween 20/NaDC are quoted from the introduction of a 2026 JCIM paper that cites earlier work; the primary papers were not opened, so these are FULL for "what that paper says" but secondary for the measurement.
- The Triton CMC of 300 uM is the authors' stated value in a bilayer-assay buffer (Nanomaterials 2023); buffer not checked, not pure water.
- DDM CMC 0.139 mM is in PIPES/CaCl2 at 19 C, not pure water at 25 C.
- 24 rows are `NOT READ`: recalled values, included only as placeholders to be replaced. Do not use them as evidence.
- Raw downloaded XML kept in the scratchpad only, not in the repo.
