"""Check the model against the public experimental points in data/lit/validation_points.csv.

What is compared:
  V1  SARS-CoV-2 envelope inactivation by single detergents (Welch 2020, Table 4): log10 reduction vs detergent,
      concentration and matrix (culture fluid / swab material / human serum). Matrix = detergent sink (lipid-equivalents).
      Used to CALIBRATE by approximate Bayesian computation (rejection ABC); only parameters are filtered, never the data.
  V2  Patterson 2020 (different laboratory), 4 detergents, HELD OUT: infectious or not.
  V3  Erythrocyte lysis onset for Triton X-100 / SDS (ppm), a model-structure check without any fitting.
Predicted log10 reduction = -log10(1 - envelope damage), capped at the assay limit.
"""
from __future__ import annotations
import re
from pathlib import Path
import numpy as np
import pandas as pd
from .params import sample_params, load_detergents, take, DET_IDS
from .score import evaluate, ConditionBatch

ROOT = Path(__file__).resolve().parents[2]
_AP = pd.read_csv(ROOT / "data" / "priors" / "assay_priors.csv").set_index("name")   # every row tagged PRIOR-estimate
_ap = lambda k: (float(_AP.loc[k, "lo"]), float(_AP.loc[k, "hi"]))
DENSITY = {d: _ap(f"density_{d}_g_mL")[0] for d in ("triton", "np40", "tween20", "sds")}   # g/mL (v/v -> w/v)
NAME = {"Tween 20": "tween20", "Triton X-100": "triton", "SDS": "sds", "NP-40": "np40"}
SINK_mM = {"tissue culture fluid": _ap("sink_culture_mM"), "pooled swab material": _ap("sink_swab_mM"),
           "human serum": _ap("sink_serum_mM"), "virus stock in DMEM (4% FBS stock)": _ap("sink_culture_mM")}
LR_CAP = 7.0
DETS = ["triton", "np40", "tween20", "sds"]


def _num(v):
    if isinstance(v, (int, float)): return float(v), False
    s = str(v)
    m = re.match(r"\s*(>=|>)?\s*([0-9.]+)", s)
    return (float(m.group(2)), m.group(1) is not None) if m else (np.nan, False)


def load_welch() -> pd.DataFrame:
    d = pd.read_csv(ROOT / "data" / "lit" / "validation_points.csv")
    w = d[d.dataset_id.str.startswith("WELCH_T4")].copy()
    w["det"] = w.detergent.map(NAME)
    w["conc_mM"] = w.concentration_value * 1e4 * w.det.map(DENSITY) / w.det.map(load_detergents().set_index("id").mw)
    vals = w.value.map(_num)
    w["obs"] = [v[0] for v in vals]; w["censored"] = [v[1] for v in vals]
    w["sink_lo"] = w.medium_or_salt.map(lambda m: SINK_mM[m][0]); w["sink_hi"] = w.medium_or_salt.map(lambda m: SINK_mM[m][1])
    return w.reset_index(drop=True)


def load_patterson() -> pd.DataFrame:
    d = pd.read_csv(ROOT / "data" / "lit" / "validation_points.csv")
    p = d[d.dataset_id.str.startswith("PATT_")].copy()
    p["det"] = p.detergent.map(NAME)
    p["conc_mM"] = p.concentration_value * 1e4 * p.det.map(DENSITY) / p.det.map(load_detergents().set_index("id").mw)
    p["inactivated"] = p.value.str.contains("complete", case=False)
    return p.reset_index(drop=True)


MEDIUM_OF = {"tissue culture fluid": "culture", "virus stock in DMEM (4% FBS stock)": "culture",
             "pooled swab material": "swab", "human serum": "serum"}
MEDIUM_RANGE = {"culture": _ap("sink_culture_mM"), "swab": _ap("sink_swab_mM"), "serum": _ap("sink_serum_mM")}


def sink_draws(n, rng):
    """One latent draw per medium per parameter set, shared by every point in that medium."""
    return {m: np.exp(np.log(lo) + rng.random(n) * (np.log(hi) - np.log(lo))) for m, (lo, hi) in MEDIUM_RANGE.items()}


def predict_lr(P, pts: pd.DataFrame, sinks: dict, T_C=22.0, salt_M=0.15, cap=None):
    """Predicted log10 reduction for every point under every parameter draw: (n_draws, n_points)."""
    cap = LR_CAP if cap is None else cap
    n = P["rsat"].shape[0]
    ids = P["ids"]
    out = np.zeros((n, len(pts)))
    for j, r in pts.reset_index(drop=True).iterrows():
        Pj = dict(P)
        Pj["L_host_mM"] = sinks[MEDIUM_OF[r.medium_or_salt]]
        C = np.zeros((n, len(ids))); C[:, ids.index(r.det)] = r.conc_mM
        res = evaluate(ConditionBatch.make(C, T_C, salt_M), Pj)
        out[:, j] = np.minimum(-np.log10(np.maximum(1 - res["env_damage"], 10.0 ** -cap)), cap)
    return out


def distance(pred, w: pd.DataFrame):
    obs = w.obs.values[None, :]; cens = w.censored.values[None, :] | (w.obs.values[None, :] >= 5.5)
    err = np.where(cens, np.maximum(0.0, obs - pred), np.abs(obs - pred))
    return np.sqrt((err ** 2).mean(1))


def run_abc(n=20000, keep=0.01, seed=0, cap=None):
    rng = np.random.default_rng(seed)
    w = load_welch(); pt = load_patterson()
    P = sample_params(n, rng, ids=DET_IDS)
    sinks = sink_draws(n, rng)
    pred = predict_lr(P, w, sinks, cap=cap)
    dist = distance(pred, w)
    k = max(20, int(n * keep))
    idx = np.argsort(dist)[:k]
    pp = predict_lr(P, pt, sinks, cap=cap)          # held out: never used in `dist`
    return {"P": P, "sinks": sinks, "post_idx": idx, "dist": dist, "welch": w, "patt": pt,
            "pred_welch": pred, "pred_patt": pp, "n": n}


RBC_LIPID_mM = _ap("rbc_lipid_mM")  # author estimate, data/priors/assay_priors.csv


def c50_lysis(P, det, T_C=25.0, salt_M=0.15, grid=np.logspace(-4.5, 1.0, 40), level=0.5):
    """Detergent concentration (mM) at which model host lysis crosses `level` (0.5 = C50, 0.1 = C10), per draw (NaN if never)."""
    n = P["rsat"].shape[0]
    ids = P["ids"]
    rng = np.random.default_rng(5)
    Pj = dict(P)
    Pj["L_host_mM"] = np.exp(np.log(RBC_LIPID_mM[0]) + rng.random(n) * np.log(RBC_LIPID_mM[1] / RBC_LIPID_mM[0]))
    lys = np.zeros((n, len(grid)))
    for g, c in enumerate(grid):
        C = np.zeros((n, len(ids))); C[:, ids.index(det)] = c
        lys[:, g] = evaluate(ConditionBatch.make(C, T_C, salt_M), Pj)["host_lysis"]
    out = np.full(n, np.nan)
    for i in range(n):
        j = np.argmax(lys[i] >= level)
        if lys[i, j] >= level:
            out[i] = grid[j] if j == 0 else np.exp(np.interp(level, lys[i, j - 1:j + 1], np.log(grid[j - 1:j + 1])))
    return out


def classify_accuracy(pred_lr, inactivated, thr=2.0):
    """Fraction of draws, per point, that call it correctly (pred >= thr means inactivated)."""
    called = pred_lr >= thr
    return (called == inactivated[None, :]).mean(0)
