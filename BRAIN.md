# BRAIN: detergent-membrane-model (durable why and how)

## What it is (3 lines)
A transparent equilibrium model of detergent mixtures acting on a host cell membrane, a viral envelope and a capsid, with
public parameters only, Monte Carlo over author-estimated prior ranges (see docs/PRIORS.md), Pareto search, Sobol sensitivity and a small calibration
on public SARS-CoV-2 inactivation data. Question: is there any mixture that lyses the host but spares the virus?
Answer in the model: rarely; the envelope is host-derived so the levers are small. Model-based, not lab-validated.

## Map
```mermaid
graph LR
 P[priors csv: CMC, Rsat, Rsol, beta, rho] --> M[mixing: Corrin-Harkins + regular solution + sink]
 L[lipidomes: Gerl 2012, Brugger 2006] --> K[kappa: envelope vs host resistance]
 M --> S[score: permeabilisation + solubilisation + capsid]
 K --> S
 S --> MC[Monte Carlo draws] --> O[search + Pareto] --> R[revalidate on fresh draws]
 S --> SA[Sobol]
 V[Welch 2020 / Patterson 2020] --> ABC[rejection ABC] --> MC
 R --> D[dashboard]
```

## Decisions (dated 2026-12-24)
* Equilibrium thermodynamics, not MD: MD needs Martini topologies, GPUs and free-energy runs; stated as future Explorer work. Rejected: a short CPU run that would converge nothing.
* Capsid damage driven by free monomer: makes nonionics safe by construction (rejected: unfitted per-detergent denaturation midpoints with no data). Flagged as the main structural assumption.
* kappa defined relative to the host membrane at 37 C (first version used a PC reference and made the host itself unlysable by leakage: bug found and removed).
* 'steric' factor for Tween added after the validation exposed a Tween 20 failure; flagged POST-HOC. Rejected: silently widening rho.
* Winners re-measured on fresh draws (search P(success) was optimistic). Rejected: reporting search-time numbers.
* Null control with envelope = host and nu = 1 shows 0 % window, by arithmetic (not a discovery).
* Early run bug: the control scenario made almost everything Pareto-optimal (44,813 picks); capped at 600 front points.
* No buffer recipe, no pH/salts/additives anywhere (HELD-BACK.md).

## Believed, and on what evidence
* Conditional on assumed priors (calibration cannot constrain selectivity): the gap between host and envelope drives any selectivity; influenza-like median candidate ~8 %, best ~15 % of untouched draws (2-30 % across range changes, 0-2 % without the lattice term); HIV-like ~31-39 %; null control 0 % by arithmetic.
* Mixtures do not beat singles under these priors: paired difference +2 points [-1, +5] (model-only; synergy ranges unsourced).
* Host lipid load/sink dominates variance: Sobol ST 0.70-0.74.
* Equilibrium is incomplete: Tween 20 mismatch (not predicted when held out); red-cell onset model 2-3x too high (Triton), SDS ratio unverified (cited paper's units not checked) at like endpoints. Patterson is a replicate, not a hold-out.

## Open questions
Measure kappa ratios by dye-leakage liposomes; read the paywalled primary sources for Rsat/Rsol and beta; test mixed-micelle capsid protection; kinetics; add correlated priors; Martini 3 free energies on Explorer.

## Vocabulary
CMC, micelle, beta, Rsat/Rsol, kappa, rho, nu, sink, ABC, Sobol: see `dashboard/glossary.py` and `docs/TEACH.md`.

## Pointers
`docs/METHODS.md` equations; `DATA.md` sources and read methods; `docs/FINDINGS.md`; `results/headline.json`.
