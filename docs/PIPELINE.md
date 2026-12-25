# PIPELINE.md: each stage, its inputs and outputs, how it is typically done, the best current method

| # | Stage | Input | Output | Typical practice | Best current method (tag) | How it would be used next |
|---|---|---|---|---|---|---|
| 1 | Define the two-sided goal | which host cell, which virus class | objectives: host lysis (max), envelope and capsid integrity (keep) | pick a detergent from a protocol | explicit multi-objective formulation (Pareto) | choose per project; thresholds are declared in `optimize.py` |
| 2 | Collect detergent constants | CMC, aggregation number, HLB, Rsat/Rsol, beta | `data/priors/*.csv` ranges | read a vendor sheet | systematic review with a tag per number; quantum/ML predictors for gaps (NOT READ) | replace PRIOR-estimate rows with FULL-read values; the Sobol table says which first |
| 3 | Mixed-micelle thermodynamics | totals, salt, T, beta | monomer concentrations, micelle composition | ideal (Clint) mixing | regular-solution theory with beta (Rubingh; Holland & Rubingh) (NOT READ) | measure beta for the 3-4 pairs the model favours (tensiometry) |
| 4 | Membrane partition and 3-stage response | monomers, lipid load, Rsat, Rsol | permeabilisation, solubilisation | turbidity curves per detergent per liposome | Lichtenberg effective-ratio framework (abstract read) | calibrate Rsat/Rsol on liposomes of the cells' actual composition |
| 5 | Lipid composition | lipidomes | x_chol, x_sm per membrane | literature averages | measured lipidomes (Gerl 2012, Brugger 2006: FULL) | lipidome the cell and virus you actually use |
| 6 | Ordering and temperature | composition, T | resistance kappa | assume equal | detergent-resistant membrane phase diagrams; Martini 3 patches (NOT READ) | compute kappa by free-energy simulation on Explorer |
| 7 | Capsid response | free monomers | capsid integrity | assume nonionics are safe | thermal-shift / mass photometry of capsids in detergent (NOT READ) | measure for the real capsid |
| 8 | Uncertainty propagation | ranges | distributions of outcomes | one best guess | Monte Carlo with common random numbers (this repo) | add measured correlations among parameters |
| 9 | Search and Pareto | scores | front, p_success, worst-case margin | grid of 3 ratios | exhaustive pairs/triples + random 10-component; Pareto | Bayesian optimisation with real assays |
| 10 | Sensitivity | model | Sobol S1/ST | one-at-a-time | variance-based (Sobol/Saltelli) (tested) | rank the next measurements |
| 11 | Calibration and validation | experiments | ABC posterior; hold-out | none | ABC rejection; hierarchical Bayesian models | more public points, and ours |
| 12 | Molecular simulation | system, force field | Rsat, kappa, mechanisms | not done here | Martini 3 CG-MD + free energies (NOT READ) | **future Explorer work**: infeasible on this CPU box in a bounded way (a 100-detergent, 1000-lipid patch for microseconds needs GPUs/cluster); see HELD-BACK |
| 13 | Experimental plan | top candidates | design of experiments | one factor at a time | factorial/response-surface DOE seeded from the model's Pareto set | the model supplies the factor ranges |

## Why no coarse-grained MD here
A Martini-style detergent-membrane system needs Martini 3 topologies for each detergent (public, but not downloaded or
checked by this build), a simulation engine set up for them, many thousands of coarse-grained beads, and microsecond trajectories with free-energy
methods to give converged `Rsat` and `kappa`. That is cluster/GPU work under fair-use rules; a CPU run bounded to a
few minutes would show nothing converged. It is stated as future work, not faked.
