"""Global sensitivity analysis: Sobol indices (Saltelli/Jansen estimators) and rank correlations.
Self-contained so the numbers do not depend on a library version."""
from __future__ import annotations
import numpy as np
from scipy.stats import qmc, spearmanr
from .params import params_from_unit, param_labels
from .score import evaluate, ConditionBatch


def model_fn_factory(ids, frac, conc_mM, T_C, salt_M, output, env_name="influenza_virion"):
    frac = np.asarray(frac, float)

    def f(U):
        P = params_from_unit(U, ids)
        C = np.broadcast_to(frac * conc_mM, (U.shape[0], len(ids))).copy()
        r = evaluate(ConditionBatch.make(C, T_C, salt_M), P, env_name=env_name)
        return output(r)
    return f


def sobol_indices(f, d, n_base=2048, seed=0):
    """First-order S1 and total ST. Cost n_base*(d+2) evaluations. Saltelli 2010 / Jansen 1999 estimators."""
    sob = qmc.Sobol(2 * d, scramble=True, seed=seed)
    AB = sob.random(n_base)
    A, B = AB[:, :d], AB[:, d:]
    fA, fB = f(A), f(B)
    var = np.var(np.concatenate([fA, fB]))
    S1 = np.zeros(d); ST = np.zeros(d)
    for i in range(d):
        ABi = A.copy(); ABi[:, i] = B[:, i]
        fABi = f(ABi)
        S1[i] = np.mean(fB * (fABi - fA)) / var
        ST[i] = 0.5 * np.mean((fA - fABi) ** 2) / var
    return S1, ST, var


def spearman_scan(f, d, n=4000, seed=0):
    U = np.random.default_rng(seed).random((n, d))
    y = f(U)
    return np.array([spearmanr(U[:, i], y)[0] if np.std(U[:, i]) > 0 else 0.0 for i in range(d)])
