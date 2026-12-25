# PRIORS: what is sourced and what is an author estimate

Every parameter range the Monte Carlo draws from is an **author-estimated prior range** unless a row below says a value from a paper lies inside it.
A range 'checked' against a paper is not contradicted by it; it was still chosen by the author, not derived from data. These are assumptions, not literature ranges.

| group | ranges | carry a note that a paper value lies inside (older notes, not all re-verified) | note |
|---|---|---|---|
| detergent parameters (per-detergent ranges) | 90 | 5 | CMC only (origin-tagged + newly checked: chaps, sds) |
| mixing interaction beta (per class pair) | 21 | 2 | quoted second-hand |
| membrane / capsid / sink parameters | 13 | 0 |  |
| assay assumptions (sinks, densities, red-cell lipid) | 8 | 0 |  |
| **total** | **132** | **7** | |

**What the checks table below supports:** 2 of 132 ranges (CHAPS and SDS CMC) contain a value we read in an open paper; a third (Triton X-100 CMC) contains one only under an uncertain passage assignment; 3 other paper values lie outside the assumed ranges (Triton X-100 0.16 mM, Tween 20 (PS20) 0.03 mM, Tween 80 (PS80) 0.022 mM). The remaining ranges are assumptions; 7 carry an older, not re-verified origin note.

## Values read in open full text (Europe PMC open-access only) and compared with the ranges

Read method for all rows: UNVERIFIED-FULL (open-access XML via Europe PMC, read by a sub-agent; the author did not re-read each passage; licence text not checked). Three CMC values (Triton X-100 0.16 mM, Tween 20 0.030 mM, Tween 80 0.022 mM) lie **outside** the assumed ranges; the ranges were not changed in this pass. Not found by Europe PMC open-access queries: Rsat/Rsol effective ratios (any detergent), beta for SDS/Triton and Triton/Tween, hemolysis HC50 for Triton or SDS, CMC for NP-40, digitonin, sarkosyl, deoxycholate (a different paper was already tagged), octyl glucoside.

| parameter | detergent | value | unit | conditions | source | inside assumed range? | note |
|---|---|---|---|---|---|---|---|
| CMC | SDS | 8.23 | mM | in water, 25C, streaming-potential method (conductivity gave 8.18); lit 7.9-8.2 | PMC12449752 (doi:10.1002/elps.8145) | True | assumed range 7.0-9.0 mM |
| CMC | CHAPS | 5.8 | mM | in water, 25C, streaming potential; table lit range 5.4-11 | PMC12449752 (doi:10.1002/elps.8145) | True | assumed range 4.0-10.0 mM |
| CMC | Triton X-100 | 0.16 | mM | in 15 mM NaCl, 25C, streaming potential; table lit range 0.19-0.27 | PMC12449752 (doi:10.1002/elps.8145) | False | assumed range 0.2-0.9 mM |
| CMC | Triton X-100 | 0.274 | mM | ddH2O 25C force tensiometry; value assigned to TX-100 by order of text (preceding sentence cut); 0.345-0.432 in protein matrices 14-17C | PMC10177830 (doi:10.3390/ijms24097920) | True | assumed range 0.2-0.9 mM |
| CMC | Tween 20 (PS20) | 0.03 | mM | ddH2O 25C force tensiometry (0.030-0.071 in protein matrices 14-17C) | PMC10177830 (doi:10.3390/ijms24097920) | False | assumed range 0.04-0.08 mM |
| CMC | Tween 80 (PS80) | 0.022 | mM | ddH2O 25C force tensiometry (0.013 mM in plasma protein matrix 17C) | PMC10177830 (doi:10.3390/ijms24097920) | False | assumed range 0.01-0.015 mM |
| CMC | Triton X-100 | 0.2 to 0.9 | mM | supplier-reported range; experimental value 0.62 mM; buffer/temperature not seen in passage | PMC11975162 (doi:10.1002/bit.28947) | True | supplier-quoted range that equals the assumed range (so not independent evidence); experimental value 0.62 mM was in the passage |
| beta (Rubingh, micelle) anionic/nonionic | SDBS + AEO-9 (not SDS/Triton) | -1.14 to -0.39 | dimensionless | 25C, SDBS mole fractions alpha1 0.1-0.9, tensiometry; negative = synergy; AEO-3 also negative (e.g. -1.52 at alpha1=0.1) | PMC11505994 (doi:10.3390/bios14100505) | nan | different pair (SDBS/AEO-9); assumed anionic/nonionic range -5.0 to -1.5; value -1.14 to -0.39 lies outside (weaker synergy) |

## Other hard-coded or assumed numbers

`data/priors/assay_priors.csv` holds the matrix sink ranges, the red-cell lipid load and the density conversions. The serum sink was chosen near the serum rows it is then fitted to (circular).
