# Methods: the model, equation by equation

Everything here is implemented in `src/detmem/` and tested in `tests/test_detmem.py`. The model is **mechanistic and
equilibrium-based**: it asks what mixture of molecules sits where when nothing is changing any more. It does not
simulate time (see "What is not modelled").

Symbols: `i` = a detergent, `m` = a membrane (host plasma membrane or viral envelope), `C_i` total concentration,
`w_i` free-monomer concentration, `x_i` mole fraction of `i` in the mixed micelle, `L` lipid concentration.

## 1. Critical micelle concentration (CMC), corrected for salt and temperature
`cmc_effective` in `mixing.py`.
* Salt (Corrin-Harkins law, 1947): `CMC = A (CMC + Cs)^(-B)` with `Cs` the added monovalent salt and `B` a
  detergent-specific slope (about 0.5-0.7 for ionic detergents, about 0 for nonionic). `A` is fixed so that
  `CMC(Cs=0)` equals the water value. Solved by fixed-point iteration (a contraction because `B < 1`).
* Temperature: `CMC(T) = CMC(25 C) * exp(cT * (T - 25))`, with small coefficients `cT` (an author estimate; the
  true dependence of nonionic ethoxylates is U-shaped and weak over 4-45 C).

## 2. Mixed micelles: regular-solution theory with an interaction parameter beta
`ln_activity`, `equilibrium` in `mixing.py`.
* A micelle containing several detergents is treated as a non-ideal mixture. Rubingh (1979) gave the binary case;
  Holland & Rubingh (1983) the multicomponent one. The activity coefficient of `i` inside the micelle is
  `ln f_i = sum_{j!=i} beta_ij x_j^2 + sum_{j<k; j,k!=i} (beta_ij + beta_ik - beta_jk) x_j x_k`.
  `beta_ij < 0` means the pair mixes better than ideal (attraction, "synergy"); `beta = 0` is ideal mixing.
* When micelles exist, the free monomer of each detergent is `w_i = x_i f_i CMC_i`. Without micelles the monomer is
  just the total divided by the sink factor below.
* The membrane acts as a **sink** that binds detergent linearly with a partition constant `K_i = Rsat_i / (kappa_i CMC_i)`;
  the host lipid pool `L_host` therefore multiplies each detergent's apparent total by `B_i = 1 + L_host K_i`.
* Mass balance, solved to numerical precision for every sample: `C_i = B_i w_i + M x_i`, where `M` is the total
  detergent in micelles (zero below the mixed CMC). The solve is vectorised (outer loop on `f`, inner bisection on `M`).
* Tests: the binary mixed CMC equals an independent root-finder's answer within 1 %; ideal mixing reproduces
  Clint's law; the mass balance closes; free monomer never exceeds the total.
* Ionic-nonionic pairs gain their (negative) beta from the relief of head-group charge repulsion; salt screens that
  repulsion, so `beta_eff = beta0 / (1 + Cs / Cs_half)` for any pair containing an ionic detergent (an author
  estimate with a wide range, `beta_salt_half_M`).

## 3. Lichtenberg's three-stage membrane model, made quantitative
`evaluate` in `score.py`.
* Stage 1: detergent partitions into the intact bilayer. Stage 2: the bilayer is saturated and mixed micelles
  coexist with it. Stage 3: all lipid is in mixed micelles. The boundaries are the effective detergent-to-lipid
  ratios `Rsat` (saturation) and `Rsol` (complete solubilisation) (Lichtenberg 1985 and later; reviewed by Lichtenberg,
  Ahyayauch & Goni 2013 - **abstract only read**, see `docs/LITERATURE.md`).
* **Permeabilisation** (leaks open before the membrane dissolves): `P_m = logistic((z_m - s50) / tau)` with
  `z_m = sum_i w_i / (kappa_im CMC_i)`, the fraction of the bilayer's detergent capacity used up (1 = saturated).
* **Solubilisation**: `S_m = clip((R - Rsat_m) / (Rsol_m - Rsat_m), 0, 1)` with the pooled ratio
  `R = (sum_i C_i - sum_i w_i) / L`. `Rsat_m` and `Rsol_m` are the micelle-composition-weighted values for the mixture
  multiplied by `kappa_m^gamma`.
* **Damage**: `1 - (1 - P_m)(1 - S_m)`. Host lysis is the damage of the host membrane; envelope integrity is one
  minus the damage of the envelope membrane, which sits in the same tube and sees the same monomer pool.

## 4. Why the envelope differs from the host membrane: resistance `kappa`
`kappa` in `score.py`.
* Cholesterol and sphingomyelin pack lipids tightly (a "liquid-ordered" state). Detergents extract ordered
  membranes less readily at low temperature - the basis of detergent-resistant membranes (Brown & London 1998,
  recalled, **not read**).
* `ln kappa_i,m = rho_i [ s(T) A_m - s(T_ref) A_host ] (+ ln nu_env for an envelope) + ln steric_i`, where
  `A = a_chol x_chol + a_sm x_sm`, `s(T) = s_min + (1 - s_min) / (1 + exp((T - T_ord) / width))` is how much
  ordering is left at temperature `T`, and `T_ref = 37 C` is where the host's `kappa` is defined to be 1.
* `rho_i` is how strongly detergent `i` senses ordering: about 1 for Triton X-100/NP-40, smaller for Tween,
  deoxycholate, CHAPS, octyl glucoside, near 0 for SDS, and **negative for digitonin**, which binds cholesterol
  and therefore preferentially attacks cholesterol-rich membranes.
* `nu_env` is the extra stiffness of an envelope from its protein lattice relative to the host's cortex; it is the
  parameter we know least about and the sensitivity analysis says so.
* `steric_i` (Tween only, range 1-8) is a post-hoc term added after the validation (section 8): the equilibrium
  model alone would call Tween 20 an effective envelope disruptor at concentrations where measurements find none.
  It stands for slower penetration of an ordered membrane by a very large head group. **It is a calibration knob,
  not a derived physical constant.**
* Compositions come from measured lipidomes (`data/compositions.csv`, each row with source and read method): MDCK
  apical membrane vs influenza virion (Gerl 2012), and HIV-1 vs the T-cell line it was grown in (Brugger 2006;
  whole cell, so enrichment is an upper bound).

## 5. Capsid: protein, not lipid
`evaluate` in `score.py`.
* A capsid is a protein shell. Nonionic and zwitterionic detergents do not unfold most proteins because their
  monomers bind weakly and their micelles do not bind to folded surfaces cooperatively; ionic detergents (SDS,
  sarkosyl, at high concentration deoxycholate) bind cooperatively and unfold.
* We therefore drive capsid damage by **free monomer** concentration, not total: `1 - exp(-sum_i (w_i /
  (C_denature_i phi))^n)`. Nonionics have a monomer ceiling at their CMC far below `C_denature`, so they cannot hurt the
  capsid in the model **by construction**. `phi` (0.3-3) is capsid robustness. This encodes a classification
  (nonionic = mild) taken from the literature, not a computed result; capsids with exposed hydrophobic
  pockets are exactly where it could be wrong.

## 6. Scores and the two-sided objective
* `host_lysis` = damage of the host membrane.
* `preserve_enveloped = min(envelope integrity, capsid integrity)`; `preserve_capsid_only = capsid integrity`.
* A candidate **succeeds** in one parameter draw if `host_lysis >= 0.90` and preservation `>= 0.80`
  (thresholds in `optimize.py`; arbitrary but declared; the Pareto front does not depend on them).

## 7. Uncertainty and search
* **Monte Carlo over author-estimated prior ranges** (2 of 132 contain a value read in a paper without caveat, 3 paper values lie outside; see `docs/PRIORS.md`): every parameter has a range (`data/priors/*.csv`, each row tagged
  with its origin). 96 independent draws, the same draws for every candidate (common random numbers, so
  differences between mixtures are paired, not noise).
* **Search**: all 10 single detergents, 405 pairs and 4,320 triples on a 10 % ratio grid, plus 2,500 random
  10-component mixtures, each on a 25-point concentration grid (0.1-100 mM total) = 180,875 candidates screened
  at mid-range parameters, then about 2,100 (Pareto points, best by worst-case margin, all singles, a band of strong lysers)
  evaluated by Monte Carlo.
* **Pareto front** on (mean host lysis, mean preservation). Also reported: `p_success`, and `margin_p10`, the 10th
  percentile of `min(lysis, preservation)` (a worst-case view).
* **Sensitivity**: Sobol first-order and total indices (Saltelli/Jansen estimators, tested on the Ishigami
  function) and Spearman rank correlations, on the success margin, with all parameters of the mixture's detergents
  and the membrane block varied together.

## 8. Calibration and validation (`validation.py`)
* Data: `data/lit/validation_points.csv`, 16 SARS-CoV-2 inactivation points from Welch et al. 2020 (Table 4),
  4 from Patterson et al. 2020. Matrix (culture fluid, swab material, human serum) sets the detergent sink.
* **Rejection ABC** (approximate Bayesian computation): draw 30,000 parameter sets from the prior, predict every
  Welch point, keep the 1 % with the smallest root-mean-square error (lower bounds only penalised when the prediction
  falls below them). The model is then run with those 300 sets as the "calibrated" alternative to the prior sets.
* Patterson points (not used to choose parameters) are **a replicate of the calibration conditions, not an independent validation**:
  same four detergents, same virus, same concentration and time as Welch rows. A trivial rule ("everything is inactivated") scores 3 of 4.
  `V2b` repeats the prediction after refitting without that detergent's Welch rows (leave-one-detergent-out).
* **Informativeness** (`results/calibration_informativeness.json`): 11 of 16 points are predicted at the cap (also at a cap of 12), 10 observed values are
  >= 5.5 log10 lower bounds, only 5 points carry shape information, the 3 serum rows share one prediction (no time in the model), and posterior
  widths of the envelope/host parameters stay at 76-96 % of the prior. Calibration cannot constrain selectivity. SARS-CoV-2 is predicted with the influenza-virion
  envelope composition; host lysis is not calibrated; selectivity was never validated.
* The ABC script draws 30,000 parameter sets (the library default in `run_abc` is 20,000).
* Hemolysis onset (Triton X-100, SDS) is an uncalibrated structure check, compared at like endpoints (model C10 vs first detectable lysis); the red-cell lipid load is an author estimate (`data/priors/assay_priors.csv`).

## 9. Headline robustness (`scripts/run_headline_robustness.py`)
* Candidates are chosen on 500 prior draws and scored on 500 untouched draws; the median candidate and the paired mixture-minus-single difference (bootstrap interval) are reported.
* The same candidates are re-scored under changed prior ranges (R1 table). "Fraction of draws" intervals from more draws only shrink Monte Carlo noise; they say nothing about whether a laboratory mixture works.

## Known inconsistencies (not fixed)
* Solubilisation onset scales resistance by `kappa^gamma`, the sink binding constant by `kappa^1`.
* `L_host_mM` is both "lipid to solubilise" and a lumped sink for protein and nucleic acid.
* Rsat/Rsol priors are recalled pure-phosphatidylcholine values applied to a cholesterol-rich membrane; the absolute-scale error is hidden in `L_host_mM`.
* `s50` (leak onset) and the ionic salt-screening term have no source.

## What is not modelled (stated so nobody has to guess)
* **Kinetics.** Real lysis takes seconds to hours depending on the detergent (flip-flop and monomer exchange are
  slow for large head groups). `steric` is the only nod to this.
* **Detergent binding to proteins and nucleic acids** beyond a single lumped sink (`L_host_mM`, 0.5-10 mM
  lipid-equivalents).
* **Cell biology**: cortex, nuclear envelope, organelles as separate targets, cell density.
* **Non-additive effects of buffer components** (pH, divalent ions, chaotropes, reducing agents, nucleases).
* **Detergent-specific viral targets**: a capsid that is stabilised or destabilised by specific lipids or ions.
* **Any experimental measurement of our own.** Nothing in this repository was measured in a laboratory by us.
