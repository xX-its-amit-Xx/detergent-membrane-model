"""The scoring model. One call evaluates a batch of (mixture, condition, parameter-draw) triples.

Stages (Lichtenberg's three-stage detergent-membrane picture, made quantitative):
  1. equilibrium of monomers, mixed micelles and a host-lipid sink  (mixing.equilibrium)
  2. permeabilisation   P_m = logistic((z_m - s50)/tau),  z_m = sum_i w_i / (kappa_im * CMC_i)
     (z_m is the fraction of the bilayer's detergent capacity used up; 1 = saturated)
  3. micellar solubilisation  S_m = clip((R - Rsat_m)/(Rsol_m - Rsat_m), 0, 1),  R = (D_total - monomers)/lipid
  damage_m = 1 - (1-P_m)(1-S_m)
  capsid: protein unfolding driven by detergent MONOMERS: 1 - exp(-sum (w_i/(cdn_i*phi))^n)
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .mixing import cmc_effective, beta_effective, equilibrium
from .params import load_compositions


@dataclass
class ConditionBatch:
    C_mM: np.ndarray      # (n,N) total concentration of each detergent, mM
    T_C: np.ndarray       # (n,)
    salt_M: np.ndarray    # (n,)

    @staticmethod
    def make(C_mM, T_C=25.0, salt_M=0.15):
        C = np.atleast_2d(np.asarray(C_mM, float))
        n = C.shape[0]
        return ConditionBatch(C, np.broadcast_to(np.asarray(T_C, float), (n,)).copy(),
                              np.broadcast_to(np.asarray(salt_M, float), (n,)).copy())


def order_factor(T_C, T_ord, width, s_min):
    """Fraction of ordering-based (cholesterol/sphingomyelin) resistance still present at T."""
    return s_min + (1.0 - s_min) / (1.0 + np.exp((T_C - T_ord) / width))


T_REF = 37.0  # C. Rsat/Rsol/CMC-derived capacities are taken to describe the host membrane at 37 C (kappa_host = 1 there).


def kappa(P, T_C, comp, host_comp, env: bool):
    """Resistance of a membrane relative to the host plasma membrane at 37 C, per detergent (kappa>1 = harder
    to saturate). Ordering (cholesterol / sphingomyelin) resistance melts with temperature:
        ln kappa_i = rho_i * [ s(T) * A_m - s(T_ref) * A_host ]  (+ ln nu_env for an envelope)
        A = a_chol*x_chol + a_sm*x_sm."""
    s = order_factor(T_C, P["T_ord"], P["T_width"], P["s_min"])[:, None]
    s_ref = order_factor(np.full_like(T_C, T_REF), P["T_ord"], P["T_width"], P["s_min"])[:, None]
    A_m = (P["a_chol"] * comp[0] + P["a_sm"] * comp[1])[:, None]
    A_h = (P["a_chol"] * host_comp[0] + P["a_sm"] * host_comp[1])[:, None]
    lk = P["rho"] * (s * A_m - s_ref * A_h)
    if env:
        lk = lk + np.log(P["nu_env"])[:, None]
    return np.exp(lk) * P["steric"]


def evaluate(cond: ConditionBatch, P: dict, env_name: str = "influenza_virion", host_name: str = "mdck_apical",
             comps=None) -> dict:
    comps = comps if comps is not None else load_compositions()
    hc, hs = comps.loc[host_name, ["x_chol", "x_sm"]].astype(float)
    ec, es = comps.loc[env_name, ["x_chol", "x_sm"]].astype(float)
    n = cond.C_mM.shape[0]
    C = cond.C_mM * 1e-3
    cmc = cmc_effective(P["cmc0_M"], P["salt_B"], P["cT"], cond.T_C, cond.salt_M)
    beta = beta_effective(P["beta0"], P["ionic"], cond.salt_M, P["beta_salt_half_M"])
    k_host = kappa(P, cond.T_C, (hc, hs), (hc, hs), env=False)
    k_env = kappa(P, cond.T_C, (ec, es), (hc, hs), env=True)
    L_host = P["L_host_mM"] * 1e-3
    # host membrane is the dominant sink: K_i = Rsat_i / (kappa_i * cmc_i)
    B = 1.0 + L_host[:, None] * P["rsat"] / (k_host * cmc)
    eq = equilibrium(C, cmc, beta, B)
    w = eq["w"]
    x = eq["x"]
    z_host = (w / (k_host * cmc)).sum(1)
    z_env = (w / (k_env * cmc)).sum(1)
    perm = lambda z: 1.0 / (1.0 + np.exp(-(z - P["s50"]) / P["tau"]))
    P_host, P_env = perm(z_host), perm(z_env)
    R = (C.sum(1) - w.sum(1)) / L_host
    def sol(kmem):
        kbar = np.exp((x * np.log(kmem)).sum(1)) ** P["gamma"]
        rsat = (x * P["rsat"]).sum(1) * kbar
        rsol = (x * P["rsol"]).sum(1) * kbar
        return np.clip((R - rsat) / np.maximum(rsol - rsat, 1e-9), 0.0, 1.0)
    S_host, S_env = sol(k_host), sol(k_env)
    d_host = 1 - (1 - P_host) * (1 - S_host)
    d_env = 1 - (1 - P_env) * (1 - S_env)
    wm = w * 1e3  # mM monomer
    cap = 1.0 - np.exp(-(((wm / (P["cdn_mM"] * P["phi_cap"][:, None])) ** P["hill_cap"][:, None]).sum(1)))
    return {"host_lysis": d_host, "env_damage": d_env, "env_integrity": 1 - d_env, "capsid_damage": cap,
            "capsid_integrity": 1 - cap, "z_host": z_host, "z_env": z_env, "R_pool": R,
            "micellar": eq["micellar"], "monomer_mM": wm.sum(1),
            "preserve_enveloped": np.minimum(1 - d_env, 1 - cap), "preserve_capsid_only": 1 - cap}
