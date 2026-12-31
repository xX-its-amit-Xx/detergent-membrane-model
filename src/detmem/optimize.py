"""Mixture search, Monte Carlo robustness and the Pareto front.

Objectives (both maximised): host_lysis and preservation, where preservation is
  enveloped virus : min(envelope integrity, capsid integrity)
  capsid-only virus: capsid integrity.
A mixture "succeeds" in one parameter draw if host_lysis >= LYSIS_TARGET and preservation >= KEEP_TARGET.
"""
from __future__ import annotations
import itertools
import numpy as np
import pandas as pd
from .params import DET_IDS, take, sample_params, midpoint_params, load_detergents
from .score import evaluate, ConditionBatch

LYSIS_TARGET = 0.90
KEEP_TARGET = 0.80
CONC_GRID_mM = np.logspace(-1, 2, 25)  # total detergent, mM (0.1 to 100)


def pareto_mask(y: np.ndarray) -> np.ndarray:
    """y: (m,2) both maximised. True for non-dominated rows."""
    order = np.lexsort((-y[:, 1], -y[:, 0]))
    best = -np.inf
    mask = np.zeros(len(y), bool)
    for i in order:
        if y[i, 1] > best + 1e-12:
            mask[i] = True
            best = y[i, 1]
    return mask


def simplex_grid(k: int, step: float):
    m = int(round(1 / step))
    for c in itertools.product(range(m + 1), repeat=k - 1):
        if sum(c) <= m:
            yield np.array(list(c) + [m - sum(c)], float) / m


def structured_candidates(ids=DET_IDS, step=0.1, max_k=3):
    """All single, pair and triple mixtures on a ratio grid (fractions of total detergent, moles)."""
    N = len(ids)
    rows = []
    for k in range(1, max_k + 1):
        for comb in itertools.combinations(range(N), k):
            for f in simplex_grid(k, step):
                if k > 1 and np.any(f == 0):
                    continue  # exact k-component mixtures only
                v = np.zeros(N); v[list(comb)] = f
                rows.append(v)
    return np.array(rows)


def random_candidates(n, rng, N=len(DET_IDS), alpha=0.35):
    return rng.dirichlet(np.full(N, alpha), n)


def _expand(frac, conc):
    """All (mixture, total concentration) pairs -> arrays of fractions and conc."""
    F = np.repeat(frac, len(conc), axis=0)
    c = np.tile(conc, len(frac))
    return F, c


def run_eval(P, frac, conc_mM, T_C, salt_M, env_name="influenza_virion", chunk=20000):
    """Evaluate (frac_i * conc_i) rows against a SINGLE parameter dict P with n=1 broadcast, or per-row P."""
    n = len(frac)
    out = {}
    for s in range(0, n, chunk):
        sl = slice(s, min(n, s + chunk))
        C = frac[sl] * conc_mM[sl, None]
        Pn = P if P["rsat"].shape[0] == len(C) else _tile(P, len(C))
        r = evaluate(ConditionBatch.make(C, T_C, salt_M), Pn, env_name=env_name)
        for k, v in r.items():
            out.setdefault(k, []).append(v)
    return {k: np.concatenate(v) for k, v in out.items()}


def _tile(P, n):
    Q = {"ids": P["ids"]}
    for k, v in P.items():
        if k == "ids": continue
        Q[k] = np.broadcast_to(v[:1], (n,) + v.shape[1:]).copy()
    return Q


def mc_summary(frac, conc_mM, PS, T_C, salt_M, env_name="influenza_virion", kind="enveloped", seeds_block=None):
    """Monte Carlo over the parameter draws in PS (shared across candidates = common random numbers).
    frac: (m,N), conc_mM: (m,). Returns a DataFrame of per-candidate summaries."""
    m = len(frac); S = PS["rsat"].shape[0]
    L = np.zeros((m, S)); K = np.zeros((m, S)); E = np.zeros((m, S)); Cc = np.zeros((m, S))
    for s in range(S):
        Ps = _tile(take(PS, slice(s, s + 1)), m)
        r = evaluate(ConditionBatch.make(frac * conc_mM[:, None], T_C, salt_M), Ps, env_name=env_name)
        L[:, s] = r["host_lysis"]; E[:, s] = r["env_integrity"]; Cc[:, s] = r["capsid_integrity"]
        K[:, s] = r["preserve_enveloped"] if kind == "enveloped" else r["preserve_capsid_only"]
    ok = (L >= LYSIS_TARGET) & (K >= KEEP_TARGET)
    df = pd.DataFrame({
        "lysis_mean": L.mean(1), "lysis_p10": np.percentile(L, 10, axis=1),
        "keep_mean": K.mean(1), "keep_p10": np.percentile(K, 10, axis=1),
        "env_mean": E.mean(1), "capsid_mean": Cc.mean(1),
        "p_success": ok.mean(1), "margin_p10": np.percentile(np.minimum(L, K), 10, axis=1)})
    return df, (L, K)


def label_mixture(frac_row, ids=DET_IDS, tol=0.005):
    return " + ".join(f"{ids[i]} {frac_row[i]*100:.0f}%" for i in np.argsort(-frac_row) if frac_row[i] > tol)
