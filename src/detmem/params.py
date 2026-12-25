"""Parameter tables (author-estimated prior ranges; only a few contain a value read in a paper, see docs/PRIORS.md) and Monte Carlo sampling.

Every row of data/priors/*.csv carries an `origin` tag. 'PRIOR-estimate' means a wide range chosen by the
author from textbook-level knowledge and NOT yet matched to a quoted passage; rows are upgraded to a
read-method tag (FULL / ABSTRACT) in data/priors/*.csv as sources are read. See DATA.md.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PRI = ROOT / "data" / "priors"

_det = pd.read_csv(PRI / "detergents.csv")
DET_IDS = list(_det.id)
_beta = pd.read_csv(PRI / "beta_classes.csv")
_mem = pd.read_csv(PRI / "membrane_priors.csv").set_index("name")


def load_detergents() -> pd.DataFrame:
    return _det.copy()


def load_membrane_priors() -> pd.DataFrame:
    return _mem.copy()


def load_compositions() -> pd.DataFrame:
    """Curated membrane compositions (mole fraction of total lipid): x_chol, x_sm."""
    return pd.read_csv(ROOT / "data" / "compositions.csv").set_index("membrane")


def _draw(lo, hi, n, rng, log=False):
    lo = np.asarray(lo, float); hi = np.asarray(hi, float)
    u = rng.random((n,) + lo.shape)
    return _map(u, lo, hi, log)


def _map(u, lo, hi, log):
    lo = np.asarray(lo, float); hi = np.asarray(hi, float)
    if log and np.all(lo > 0):
        return np.exp(np.log(lo) + u * (np.log(hi) - np.log(lo)))
    return lo + u * (hi - lo)


def _mid(lo, hi, log=False):
    lo = np.asarray(lo, float); hi = np.asarray(hi, float)
    if log and np.all(lo > 0):
        return np.sqrt(lo * hi)
    return 0.5 * (lo + hi)


def _beta_pair_ranges(ids):
    d = _det.set_index("id")
    key = {}
    for _, r in _beta.iterrows():
        key[(r.class_a, r.class_b)] = (r.beta_lo, r.beta_hi)
        key[(r.class_b, r.class_a)] = (r.beta_lo, r.beta_hi)
    iu = np.triu_indices(len(ids), 1)
    lo = np.array([key[(d.loc[ids[i], "cls"], d.loc[ids[j], "cls"])][0] for i, j in zip(*iu)])
    hi = np.array([key[(d.loc[ids[i], "cls"], d.loc[ids[j], "cls"])][1] for i, j in zip(*iu)])
    return iu, lo, hi


def _pack(draw_fn, ids, n):
    """draw_fn(name, lo, hi, log) -> array of shape (n,)+lo.shape. Shared by random sampling, midpoint and
    the unit-cube mapping used for Sobol sensitivity (which also records each parameter's label)."""
    d = _det.set_index("id").loc[ids]
    N = len(ids)
    P = {"ids": list(ids)}
    P["cmc0_M"] = draw_fn("cmc", d.cmc_mM_lo.values, d.cmc_mM_hi.values, True) * 1e-3
    P["salt_B"] = draw_fn("salt_B", d.salt_B_lo.values, d.salt_B_hi.values, False)
    P["cT"] = draw_fn("cT", d.cT_lo.values, d.cT_hi.values, False)
    P["rsat"] = draw_fn("Rsat", d.rsat_lo.values, d.rsat_hi.values, True)
    P["rsol"] = np.maximum(draw_fn("Rsol", d.rsol_lo.values, d.rsol_hi.values, True), P["rsat"] * 1.2)
    P["nagg"] = draw_fn("nagg", d.nagg_lo.values, d.nagg_hi.values, True)
    P["rho"] = draw_fn("rho", d.rho_lo.values, d.rho_hi.values, False)
    P["cdn_mM"] = draw_fn("C_denature", d.cdn_mM_lo.values, d.cdn_mM_hi.values, True)
    P["steric"] = draw_fn("steric", d.steric_lo.values, d.steric_hi.values, True)
    P["ionic"] = np.broadcast_to(d.ionic.values.astype(float), (n, N)).copy()
    iu, blo, bhi = _beta_pair_ranges(ids)
    b = draw_fn("beta", blo, bhi, False)
    B = np.zeros((n, N, N))
    B[:, iu[0], iu[1]] = b
    P["beta0"] = B + np.swapaxes(B, -1, -2)
    for k in _mem.index:
        P[k] = draw_fn(k, _mem.loc[k, "lo"], _mem.loc[k, "hi"], _mem.loc[k, "dist"] == "loguniform")
    return P


def sample_params(n: int, rng: np.random.Generator, ids=None) -> dict:
    """n independent draws from the author-estimated prior ranges (each parameter independent)."""
    ids = list(ids or DET_IDS)
    return _pack(lambda name, lo, hi, log: _draw(lo, hi, n, rng, log), ids, n)


def midpoint_params(ids=None, n: int = 1) -> dict:
    ids = list(ids or DET_IDS)
    def f(name, lo, hi, log):
        m = _mid(lo, hi, log)
        return np.broadcast_to(m, (n,) + np.shape(m)).copy()
    return _pack(f, ids, n)


def param_labels(ids) -> list:
    """Labels of the columns consumed by params_from_unit, in order."""
    labels = []
    _pack_labels = []
    def f(name, lo, hi, log):
        lo = np.asarray(lo)
        if name in ("cmc", "salt_B", "cT", "Rsat", "Rsol", "nagg", "rho", "C_denature", "steric"):
            labels.extend(f"{name}[{i}]" for i in ids)
        elif name == "beta":
            iu = np.triu_indices(len(ids), 1)
            labels.extend(f"beta[{ids[i]}/{ids[j]}]" for i, j in zip(*iu))
        else:
            labels.append(name)
        return np.zeros((1,) + lo.shape) + 1.0
    _pack(f, list(ids), 1)
    return labels


def params_from_unit(U: np.ndarray, ids=None) -> dict:
    """Map points of the unit hypercube (n, d) to parameter draws; d = len(param_labels(ids))."""
    ids = list(ids or DET_IDS)
    n = U.shape[0]
    pos = [0]
    def f(name, lo, hi, log):
        lo = np.asarray(lo, float); hi = np.asarray(hi, float)
        k = int(np.prod(lo.shape)) if lo.shape else 1
        u = U[:, pos[0]:pos[0] + k].reshape((n,) + lo.shape)
        pos[0] += k
        return _map(u, lo, hi, log)
    P = _pack(f, ids, n)
    assert pos[0] == U.shape[1], (pos[0], U.shape)
    return P


def take(P: dict, idx) -> dict:
    """Slice a parameter dict along the sample axis (keeps 'ids')."""
    return {k: (v if k == "ids" else v[idx]) for k, v in P.items()}


PER_DET = ("cmc0_M", "salt_B", "cT", "rsat", "rsol", "nagg", "rho", "cdn_mM", "ionic", "steric")


def subset(P: dict, ids) -> dict:
    """Restrict a parameter dict to a subset of detergents."""
    pos = [P["ids"].index(i) for i in ids]
    Q = {"ids": list(ids)}
    for k, v in P.items():
        if k == "ids": continue
        if k == "beta0":
            Q[k] = v[:, pos][:, :, pos]
        elif k in PER_DET:
            Q[k] = v[:, pos]
        else:
            Q[k] = v
    return Q
