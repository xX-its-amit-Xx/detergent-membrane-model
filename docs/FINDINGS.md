# FINDINGS (model-based; nothing here was measured by us)

**Read this first.** Every probability below is a *share of simulated parameter draws* under **author-estimated prior ranges**
(see `docs/PRIORS.md`: 2 of 132 ranges contain a value read in a paper without caveat, 1 more under an uncertain passage assignment, and 3 paper values lie outside the ranges; the rest are assumptions). It is not the chance that a
real mixture works, and it is not a finding about real detergents. The calibration on public data cannot constrain the
quantities that create the envelope/host window (see "Validation, honestly"), so the headline is **conditional on the priors**.
The tables show how far it moves when the priors move (`results/tables/R1_headline_prior_sensitivity.csv`).

"Relaxed success" = host lysis >= 0.8 and preservation >= 0.6 in a draw; "strict" = 0.9 and 0.8. Nothing here is a formulation or a
recipe: mixture compositions and totals in `results/` are artefacts of unsourced priors and of the search-grid edges.

1. **Selective lysis of an enveloped virus is rarely achieved in the model, and how rarely depends mostly on one assumption.**
   Influenza-like envelope vs MDCK host, 25 C, prior ranges, selected on 500 draws and re-evaluated on 500 *untouched* draws:
   best candidate 15 % (selection) / 15 % (untouched); the *median* of the 23 candidates 8 %; worst 0.2 %. Across defensible
   changes to the prior ranges (R1 table: ranges half or twice as wide, cholesterol/sphingomyelin effect x0.5 or x1.5,
   host sink x0.3 or x3, mixing synergy off or doubled) the best-of-candidates value runs from 2 % to 30 %. With the protein-lattice
   term removed (`nu_env` = 1, envelope differs from host only in cholesterol/sphingomyelin) it is **0-2 %**: the window is mostly the
   assumed lattice stiffness, an unsourced number. Strict success is 0.5-1.3 % on the original fresh draws.
2. **A mixture does not beat the best single nonionic detergent *under these priors*.** Paired per-draw difference (common draws,
   best mixture minus best single, both chosen on the first 500 draws, scored on the other 500): +2.2 points, 95 % bootstrap
   interval -0.8 to +5.4 (influenza-like); -0.4 points, -4.0 to +3.2 (HIV-like). With mixing synergy switched off or doubled the
   picture is the same, but the synergy ranges (beta -5 to -1.5 for ionic/nonionic pairs) have no primary source, so this is a statement
   about the assumed priors and not about detergents. (The earlier "intervals overlap" test was weak and is replaced by the paired one.)
3. **Bigger composition gap, bigger window.** HIV-like envelope vs a whole T-cell host (upper bound): median candidate 31 %, best 39 %
   on untouched draws (20-63 % across the range changes) vs 8-15 % for influenza.
4. **Controls hold by construction, not by discovery.** With no enrichment and `nu_env` = 1 the envelope and host have identical resistance, so
   preservation = 1 - lysis and the success region (lysis >= 0.8 and preservation >= 0.6) is empty by arithmetic. The lattice-only control
   (envelope = host composition, `nu_env` 0.8-2) gives 2.9 % (calibrated draws) to 9.7 % (prior draws): the unsourced `nu_env` prior alone
   nearly reproduces the composition-driven influenza value (8-15 %).
5. **Non-enveloped virus: 100 % by construction.** The capsid is damaged only by free monomers, and nonionic monomer is capped at the
   CMC; the model cannot find a capsid that nonionics hurt.
6. **Temperature helps only slightly.** Envelope/host resistance ratio for Triton X-100: 2.11 at 4 C, 1.77 at 25 C, 1.53 at 37 C (mid-range
   parameters); best success at 4 C (10-12 %) is no better than 25 C (11-14 %) within noise.
7. **Detergent-to-lipid ratio is roughly constant as host lipid rises.** This follows from the linear-sink algebra in `score.py` (the
   solubilisation variable is detergent in micelles divided by lipid); it is not a data result and it is not a number to use.
8. **SDS paired with a nonionic is much gentler on the capsid in the model** because mixed micelles lower free SDS monomer. The size of the
   effect is a product of two unsourced priors (the SDS unfolding midpoint and the ionic/nonionic synergy), so only the direction is a result.
9. **Digitonin is the wrong tool** for a cholesterol-richer envelope (kappa ratio 0.86-1.1; it binds cholesterol).
10. **What the answer depends on** (Sobol total index, best mixture): host lipid load 0.74, order-melting temperature 0.31, resistance
    exponent gamma 0.27, envelope lattice stiffness 0.23. Caution: host lipid load is how much material the user chooses to lyse, and
    its 20-fold range is arbitrary; the result is sensitivity to *prior width*, and the lattice term (item 1) matters most for the headline.

## Validation, honestly
* **Calibration cannot constrain the selectivity window.** Of 16 Welch points, 11 are predicted at the assay cap by the calibrated
  median (and still at a looser cap of 12 log10: the model saturates to total kill) and 10 observed values are >= 5.5 log10 and are treated as
  lower bounds, which penalise only under-prediction. Only 5 points carry shape information (2 Tween 20, 3 serum), and the 3 serum rows
  (different times) get one identical model prediction because the model has no time. Posterior widths stay 76-96 % of the prior width for
  `a_chol`, `a_sm`, `T_ord`, `nu_env` (the parameters that set the envelope/host window): essentially unconstrained
  (`results/calibration_informativeness.json`, `V1_posterior_summary.csv`).
  A rank check (Spearman, calibrated median at cap 12 vs observed) is 0.82, but it mostly separates "killed" from "not killed".
* **Selectivity was never validated.** The Welch data measure virus kill only, never sparing of a host or of a capsid. SARS-CoV-2 is
  predicted with the influenza-virion envelope composition (the model has no SARS-CoV-2 lipidome), which is wrong for that virus.
* Tween 20 was wrong before calibration (the equilibrium model predicted inactivation; experiment saw none) and needs a post-hoc
  `steric` factor (calibrated median 6.1 of a 1-8 range, near the upper edge). The serum rows (1.3-2.0 log) are under-predicted (median 0.37).
* **The Patterson 2020 check is a replicate of the calibration conditions, not an independent validation.** Same four detergents, same virus,
  same concentration and time as Welch rows. A trivial rule ("everything is inactivated") scores 3 of 4; the model's 4/4 only adds Tween 20, which
  was fitted. The leave-one-detergent-out version (`V2b_...csv`: refit without that detergent's Welch rows, then predict its Patterson point)
  gives Triton, NP-40, SDS 100 % (as the prior alone nearly does and as the trivial baseline does) and **Tween 20 only 7 %**: the Tween result is not predicted.
* **Host lysis is not calibrated.** Hemolysis onset check, like endpoints: model C10 (10 % lysis) vs observed onset (first detectable
  lysis): Triton 0.21 mM vs 0.07-0.12 mM (1.8-3.0x higher); SDS 0.45 mM vs 0.005-0.023 mM (19-86x higher on paper, but the cited paper's units were
  NOT verified, so this ratio may be a unit slip and is not a finding). The previous C50 comparison used different endpoints and is kept only as a column. The red-cell lipid load is itself an author estimate.
  A host side that needs several-fold too much detergent biases every success fraction.
* No data tested mixtures. **"Mixtures do not beat singles" is a statement about the assumed priors, untested.**

## Physics inconsistencies we know about (not fixed in this version)
* The solubilisation onset scales resistance by `kappa^gamma` while the sink binding constant uses `kappa^1`; for gamma != 1 (prior 0.5-1.5) they disagree.
* `L_host` is at once "lipid to be solubilised" and a lumped sink for protein and nucleic acid.
* Rsat/Rsol ranges are for phosphatidylcholine liposomes as best the author recalls (unverified) and are applied to a cholesterol-rich plasma
  membrane; only envelope/host ratios enter, so the absolute-scale error is hidden in `L_host`.
* The leak onset `s50` is a single prior-only knob that turns "binds" into "lyses".
* Three CMC values read in open full text (Triton X-100 0.16 mM in 15 mM NaCl, Tween 20 0.030 mM, Tween 80 0.022 mM) lie slightly outside the assumed CMC ranges; the ranges were not changed in this pass (`docs/PRIORS.md`). Rsat/Rsol, SDS/Triton beta and hemolysis HC50 were **not found by** Europe PMC open-access queries.
* Ionic/nonionic salt screening (`beta/(1+Cs/Cs_half)`) and the SDS unfolding midpoint have no source.

## What would change the conclusion
Measured kappa ratios (envelope vs host liposomes, per detergent); a measured protein-lattice contribution; kinetic windows (Tween);
sink-free conditions; non-detergent levers (osmotic, mechanical). See the AI hypotheses on the dashboard.
