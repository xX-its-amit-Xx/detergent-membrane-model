# detergent-membrane-model

**Purpose.** When scientists need to get at what is inside cells while keeping a virus (its fatty envelope and its
protein shell) in one piece, they use detergents: soap-like molecules that pull membranes apart. This repository
asks, with a transparent physics model and public data only, a two-sided question: *is there any detergent mixture
and amount that bursts the host cell membrane but spares the viral envelope and capsid?* It is a modelling study
that shows how to reason about the problem and which numbers to measure first. It is **not** a recipe and **not**
validated on a real lysate.

> Built from public data; not affiliated with or endorsed by any employer; no proprietary data or code is included.

**Dashboard (browsable, clickable terms; no named-mixture explorer is shipped, see `HELD-BACK.md`):** `dashboard/index.html` (also built for static hosting).
**Learn first:** `docs/TEACH.md` (detergent chemistry from the molecule up).

## What it found (all model-based; numbers in `results/`)
**Units, once:** every percentage below is a *share of simulated parameter draws* (each draw is one possible set of values for the
model's unknown numbers), under **author-estimated prior ranges**. It is not the chance that a real mixture works, and it is not a
finding about real detergents. Only 2 of 132 ranges (SDS and CHAPS CMC) contain a value we read in an open paper without caveat; a third (Triton X-100 CMC) only under an uncertain passage assignment; three paper values lie outside the assumed ranges (Triton X-100 0.16 mM, Tween 20 0.030 mM, Tween 80 0.022 mM); the rest are assumptions (`docs/PRIORS.md`).
**Thresholds are not varied in the headline.** "Success" means lysis >= 0.8 and preservation >= 0.6, our choice. Table R2 (`results/tables/R2_threshold_sensitivity.csv`) re-scores the same candidates at 0.7/0.5 and 0.9/0.8: the influenza fixed candidate goes from about 24 % (lenient) to 15 % (as quoted) to 4 % (strict); the ranking of candidates is a separate matter.
**Sanity checks, not results:** a virus with no envelope scores 100 % by construction (the model caps nonionic free monomer), and a null control (envelope identical to host) scores 0 % by arithmetic.

**Words you need:** *log reduction* = how many factors of ten the infectious virus fell (4 log = 10,000-fold); *titre* = infectious virus per millilitre; *CMC* = critical micelle concentration, where free detergent starts forming micelles; *Rsat / Rsol* = detergent-to-lipid ratios at which a membrane is saturated / dissolved; *nu_env* = the assumed extra stiffness of the viral envelope's protein lattice; *Monte Carlo* = repeat the model over many random draws of the unknown numbers.

Terms are explained in `docs/TEACH.md` and in the dashboard glossary.

| Question | Answer (conditional on the assumed ranges) |
|---|---|
| Can a mixture burst host cells and keep an influenza-like envelope intact? | Rarely. On draws not used to pick the winner: a typical top candidate succeeds (lysis >= 0.8 and preservation >= 0.6) in about 8 % of draws, the best in about 15 %. Changing the assumed ranges moves the best from 2 % to 30 %, and to 0-2 % if the assumed protein-lattice stiffening of the envelope is removed. |
| Does a mixture beat the best single detergent? | Not under these priors: paired difference +2 points, 95 % interval -1 to +5. The mixing-synergy ranges are unsourced, so this is not a statement about real detergents. |
| A virus with a bigger cholesterol/sphingomyelin gap (HIV-like, upper bound)? | Higher: median candidate about 31 %, best about 39 % (20-63 % across range changes) |
| What does the answer depend on most? (rankings unreliable, see `docs/FINDINGS.md`) | the assumed protein-lattice term, the assumed sink (amount of lipid to lyse), the temperature where lipid order melts |
| Does the data calibration tell us the selectivity? | **No.** 11 of 16 calibration points are saturated lower bounds, the 3 serum rows share one prediction, and the parameters that set the envelope/host window stay at 76-96 % of their prior width. Selectivity (sparing) was never validated; only virus kill was. |
| Where did the model fail? | Tween 20 (needed a post-hoc factor and is not predicted when held out), serum matrix, and red-cell lysis onset (model 2-3x too high for Triton; the SDS comparison is **unverified**, because the cited paper's units were not checked, so no SDS ratio is quoted) |

> **Not a recipe.** Result files carry detergent classes, ranks and fractions of simulated draws, not named mixtures, ratios or amounts. The
> candidate-level search outputs are regenerable intermediates (gitignored) and are artefacts of unsourced priors and grid edges, not a formulation. This repository gives ranks, directions and how sensitive the answer is; it does not state a usable lysis or extraction
> buffer (see `HELD-BACK.md`).

## How the model works (one paragraph; full equations in `docs/METHODS.md`)
Free detergent molecules (monomers) exist up to a ceiling, the critical micelle concentration (CMC); beyond it they
form micelles. Mixtures form mixed micelles whose non-ideality is one number per pair (Rubingh's interaction
parameter, beta: negative means the two detergents prefer each other). Membranes take up monomers (stage 1), saturate and
coexist with mixed micelles (stage 2), then dissolve (stage 3): Lichtenberg's model. A cell membrane leaks before it dissolves, so
both leakage and dissolution are scored. "Preservation" is the smaller of the fraction of envelope left intact and the fraction of
capsid (protein shell) left folded. A viral envelope is host membrane with more cholesterol and sphingomyelin, so it resists more,
mostly in the cold. A capsid is protein and is unfolded by free monomers of ionic detergents. Uncertainty is carried by Monte Carlo
(repeating the model for many random draws of the unknown numbers) over **author-estimated prior ranges**, a Pareto search (keep
the candidates no other candidate beats on both goals) over 180,875 mixtures, Sobol sensitivity analysis (which unknown moves the
answer most), and approximate Bayesian computation (keep the random draws that best match data) on 16 public SARS-CoV-2
inactivation points. Four further points from a second paper share the calibration conditions and are reported as a replicate, not as a validation.

## Reproduce
```
pip install -r requirements.txt
make all          # one core, no downloads; tests, validation, search, Sobol, analysis, robustness, figures, dashboard (full chain not timed end to end)
make cookbook     # five runnable examples
```
Everything is seeded; no download is needed (the small literature extracts are in `data/lit/`).

## Cookbook (`cookbook/`)
1. `01_score_one_mixture.py` score a mixture with uncertainty. 2. `02_concentration_window.py` the concentration window.
3. `03_find_best_mixtures.py` Pareto search among your detergent subset. 4. `04_use_your_own_measurements.py` replace
the assumed ranges with your measured CMC or Rsat. 5. `05_calibrate_on_your_virus_data.py` ABC calibration on a table of log reductions.

## Layout
`src/detmem/` model (mixing, score, params, optimize, sensitivity, validation, geometry, api) - `tests/` unit tests -
`scripts/` pipeline - `results/` tables and figures - `data/` priors, compositions, literature extracts -
`docs/` METHODS, TEACH, PIPELINE, LITERATURE, FINDINGS, PRIORS - `DATA.md`, `HELD-BACK.md`, `BRAIN.md`.

## Honest limits
Parameter ranges are author estimates (tagged `PRIOR-estimate`; `docs/PRIORS.md`: 2 of 132 ranges contain a value read in a paper without caveat, 1 more under an uncertain assignment, and 3 paper values lie outside); calibration cannot constrain selectivity; host-cell lysis is not calibrated (red-cell check misses by several-fold);
SARS-CoV-2 is predicted with an influenza envelope composition; known physics inconsistencies are listed in `docs/FINDINGS.md`;
equilibrium only (no kinetics); no laboratory validation; no coarse-grained molecular dynamics (see `docs/PIPELINE.md`).
Read `DATA.md` for read-method tags and what was not found.

MIT licence.
