# LITERATURE.md: what was read, how, and what it supports

Read-method tags: **FULL** = the relevant passage was read in the open full text; **ABSTRACT** = abstract only;
**NOT READ** = known from memory or citation only (never used as evidence in the code). A DOI that resolves proves
the record exists, not that the paper says what a sentence claims.

## Read in full (used)
| Paper | Used for | Tag |
|---|---|---|
| Welch et al. 2020, *J Clin Microbiol* 58:e01713-20, doi:10.1128/JCM.01713-20 | Table 4: SARS-CoV-2 inactivation by Tween 20, Triton X-100, SDS, NP-40; calibration set | FULL (Table 4 re-read by the author) |
| Patterson et al. 2020, *J Infect Dis* 222:1462, doi:10.1093/infdis/jiaa507 | hold-out check (text-level) | FULL |
| Gerl et al. 2012, *J Cell Biol* 196:213, doi:10.1083/jcb.201108175 | influenza virion vs MDCK apical lipidome | FULL |
| Brugger et al. 2006, *PNAS* 103:2641, doi:10.1073/pnas.0511136103 | HIV-1 vs MT-4 lipidome | FULL |
| Simple downstream process based on detergent treatment improves yield of AAV vectors, *Mol Ther Methods Clin Dev* 2015, doi:10.1038/mtm.2015.24 | AAV capsids survive 0.5 % Triton X-100 at 37 C (yield, gel, transduction; no intact-capsid assay) | FULL |
| Cells 2025, doi:10.3390/cells14070469 | hemolysis onset vs Triton X-100/SDS (ppm) | FULL |
| Orthopox S/D, *Transfusion* 2022, doi:10.1111/trf.17131; ACS Omega 2022, doi:10.1021/acsomega.2c02585; Farcet 2021, doi:10.1002/jmv.26708 | solvent/detergent inactivation context (not used in fitting, mixtures with TNBP) | FULL |
| PLoS One 2015, doi:10.1371/journal.pone.0132696 | detergent-resistant microdomains lose order with temperature | FULL |
| Gonzalez-Nunez et al. 2026, *J Chem Inf Model*, doi:10.1021/acs.jcim.6c02030 | three Rubingh beta values quoted second-hand; defines beta | FULL (introduction; secondary quotes) |
| Farkas Agatic et al. 2025, *Molecules*, doi:10.3390/molecules30102197 | deoxycholate CMC 5.28 mM (water, 25 C) | FULL |

## Abstract only
* Lambert et al. 1998 *Biophys J* (DDM-lipid Rsat 1.0, Rsol 1.6); Opatowski, Lichtenberg & Kozlov 1997 *Biophys J* (octyl glucoside CMC 23.5 mM in PBS at 28 C);
  Lichtenberg, Ahyayauch & Goni 2013 *Biophys J* 105:289 (the three-stage model review; publisher blocks full-text download);
  Biophys J 2014 temperature-solubilisation diagrams (doi:10.1016/j.bpj.2014.10.063); Chem Phys Lipids 2023 (doi:10.1016/j.chemphyslip.2023.105327).

## Concepts the model uses, cited without having been read (NOT READ)
Rubingh 1979 (regular-solution theory for mixed micelles); Holland & Rubingh 1983 (multicomponent extension);
Corrin & Harkins 1947 (salt dependence of CMC); Tanford 1972 and Israelachvili, Mitchell & Ninham 1976 (tail
volume/length and packing parameter); Griffin 1954 and Davies 1957 (HLB); Brown & London 1998 and Schuck et al. 2003
*PNAS* (detergent-resistant membranes; the latter is paywalled); le Maire, Champeil & Moller 2000 *BBA* (detergent-protein
interactions; paywalled); Heerklotz 2008 *Q Rev Biophys* (paywalled). The code states each relationship from textbook
knowledge; **the numbers inside the ranges are not taken from these papers.**

## State of the art that would improve each stage (NOT READ; pointers for the next person)
* Martini 3 coarse-grained force field (Souza et al. 2021, *Nature Methods*) with CHARMM-GUI Martini Maker for detergent-lipid systems.
* Free-energy methods for detergent partitioning (umbrella sampling, metadynamics, alchemical transfer) to compute `Rsat` and `kappa` instead of guessing them.
* COSMOmic / COSMO-RS (Klamt and colleagues) for micelle-membrane partition coefficients.
* Machine-learned CMC and mixed-micelle beta predictors (the 2026 JCIM paper above is an example of this class).
