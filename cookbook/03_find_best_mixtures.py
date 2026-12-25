"""Cookbook 3: search all pairs and triples among a subset of detergents and print the Pareto front.
Run: python cookbook/03_find_best_mixtures.py   (about 20-40 s)"""
import sys; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from detmem.params import DET_IDS, sample_params
from detmem import optimize as O
from detmem.score import evaluate, ConditionBatch

use = ["triton", "np40", "tween20", "tween80", "chaps", "og"]       # change me
cand = O.structured_candidates(step=0.1, max_k=3)
cand = cand[(cand[:, [i for i, d in enumerate(DET_IDS) if d not in use]].sum(1) == 0)]
F, c = O._expand(cand, O.CONC_GRID_mM)
PS = sample_params(48, np.random.default_rng(1))
df, _ = O.mc_summary(F, c, PS, T_C=25, salt_M=0.15)
df["mixture"] = [O.label_mixture(f) for f in F]; df["total_mM"] = c
front = df[O.pareto_mask(df[["lysis_mean", "keep_mean"]].values)].sort_values("lysis_mean", ascending=False)
CLS = {"triton": "octylphenol nonionic", "np40": "octylphenol nonionic", "tween20": "polysorbate nonionic", "tween80": "polysorbate nonionic", "chaps": "zwitterionic", "doc": "bile salt", "sds": "anionic", "sarkosyl": "anionic", "og": "glycoside", "digitonin": "steroidal glycoside"}
front = front.assign(classes=front.mixture.map(lambda m: " + ".join(sorted({CLS[x.split(" ")[0]] for x in m.split(" + ")}))))
print("NOTE: compositions and totals are artefacts of the assumed prior ranges and the grid edges, not a formulation, so only detergent classes are printed; compare ranks and classes only.")
print(front[["classes", "lysis_mean", "keep_mean", "p_success"]].round(3).head(15).to_string(index=False))
