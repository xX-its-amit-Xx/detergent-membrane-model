"""Friendly entry points used by the cookbook. All randomness is seeded."""
from __future__ import annotations
import numpy as np
import pandas as pd
from .params import DET_IDS, sample_params, take
from .score import evaluate, ConditionBatch
from . import optimize as O


def fractions(mix: dict, ids=DET_IDS) -> np.ndarray:
    f = np.array([mix.get(i, 0.0) for i in ids], float)
    unknown = set(mix) - set(ids)
    if unknown:
        raise KeyError(f"unknown detergent(s): {sorted(unknown)}; known: {ids}")
    return f / f.sum()


def score_mixture(mix: dict, total_mM: float, T_C=25.0, salt_M=0.15, n_mc=200, seed=0,
                  host="mdck_apical", env="influenza_virion", kind="enveloped", P=None) -> dict:
    """Monte Carlo scores of one mixture (fractions of total moles; they are normalised)."""
    P = P if P is not None else sample_params(n_mc, np.random.default_rng(seed))
    n = P["rsat"].shape[0]
    C = np.tile(fractions(mix) * total_mM, (n, 1))
    r = evaluate(ConditionBatch.make(C, T_C, salt_M), P, env_name=env, host_name=host)
    keep = r["preserve_enveloped"] if kind == "enveloped" else r["preserve_capsid_only"]
    out = {"lysis_mean": r["host_lysis"].mean(), "lysis_p10": np.percentile(r["host_lysis"], 10),
           "lysis_p90": np.percentile(r["host_lysis"], 90), "keep_mean": keep.mean(), "keep_p10": np.percentile(keep, 10),
           "keep_p90": np.percentile(keep, 90), "envelope_mean": r["env_integrity"].mean(),
           "capsid_mean": r["capsid_integrity"].mean(),
           "p_success": float(((r["host_lysis"] >= O.LYSIS_TARGET) & (keep >= O.KEEP_TARGET)).mean())}
    return out


def concentration_sweep(mix: dict, grid_mM=None, **kw) -> pd.DataFrame:
    grid = np.asarray(grid_mM if grid_mM is not None else O.CONC_GRID_mM, float)
    return pd.DataFrame([{"total_mM": c, **score_mixture(mix, c, **kw)} for c in grid])
