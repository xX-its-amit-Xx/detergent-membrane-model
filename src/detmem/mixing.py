"""Mixed-micelle thermodynamics: regular-solution theory (Rubingh / Holland-Rubingh), the Corrin-Harkins
salt law, and the equilibrium of monomers, mixed micelles and a membrane sink. Vectorised over a batch.

Units: concentrations in mol/L (M) inside this module.
"""
from __future__ import annotations
import numpy as np


def cmc_effective(cmc0_M, salt_B, cT, T_C, salt_M):
    """CMC at salt `salt_M` (M, monovalent) and temperature T_C.
    Corrin-Harkins: CMC = A (CMC + Cs)^-B, anchored so CMC(Cs=0) = cmc0. Temperature: exp(cT*(T-25)).
    Shapes: cmc0_M, salt_B, cT: (n,N); T_C, salt_M: (n,)."""
    cmc0 = np.asarray(cmc0_M, float)
    B = np.asarray(salt_B, float)
    A = cmc0 * cmc0 ** B
    Cs = np.asarray(salt_M, float)[:, None]
    c = cmc0.copy()
    for _ in range(40):
        c = A * (c + Cs) ** (-B)
    return c * np.exp(cT * (np.asarray(T_C, float)[:, None] - 25.0))


def beta_effective(beta0, ionic, salt_M, half_M):
    """Ionic head-group repulsion inside a micelle is what mixing with a nonionic relieves; salt screens it.
    Pairs that include an ionic detergent are scaled by 1/(1 + Cs/half)."""
    any_ionic = np.maximum(ionic[:, :, None], ionic[:, None, :])
    scale = 1.0 / (1.0 + np.asarray(salt_M, float)[:, None, None] / np.asarray(half_M, float)[:, None, None])
    return beta0 * (1.0 + any_ionic * (scale - 1.0))


def ln_activity(x, beta):
    """Multicomponent regular solution (Holland & Rubingh 1983):
    ln f_i = sum_{j!=i} beta_ij x_j^2 + sum_{j<k; j,k!=i} (beta_ij + beta_ik - beta_jk) x_j x_k.
    x: (n,N) mole fractions summing to 1; beta: (n,N,N) symmetric, zero diagonal."""
    bx = np.einsum("nij,nj->ni", beta, x)
    t1 = np.einsum("nij,nj->ni", beta, x ** 2)
    X = x.sum(1, keepdims=True)
    # sum_j beta_ij x_j (X - x_i - x_j)
    s = bx * (X - x) - np.einsum("nij,nj->ni", beta, x ** 2)
    Q = np.einsum("ni,ni->n", x, np.einsum("nij,nj->ni", beta, x))
    t2 = 0.5 * (2.0 * s - (Q[:, None] - 2.0 * x * bx))
    return t1 + t2


def equilibrium(C_M, cmc_M, beta, sink_B, n_outer=14, n_bisect=48):
    """Solve monomer concentrations w_i for total detergent C_i given:
      - mixed micelles obeying regular-solution theory (w_i = x_i f_i cmc_i when micelles exist),
      - a membrane sink binding detergent linearly: bound_i = (B_i - 1) w_i, so w_i + bound_i = B_i w_i.
    Returns dict: w (monomer, M), x (micelle mole fractions), M (micelle detergent, M), micellar (bool).
    Mass balance: C_i = B_i w_i + M x_i."""
    C = np.maximum(np.asarray(C_M, float), 1e-30)
    n, N = C.shape
    f = np.ones((n, N))

    def solve_M(f):
        denom = f * cmc_M * sink_B
        g0 = (C / denom).sum(1) - 1.0
        lo = np.zeros(n); hi = C.sum(1) + 1e-30
        for _b in range(n_bisect):
            mid = 0.5 * (lo + hi)
            up = (C / (denom + mid[:, None])).sum(1) - 1.0 > 0
            lo = np.where(up, mid, lo); hi = np.where(up, hi, mid)
        M = np.where(g0 > 0, 0.5 * (lo + hi), 0.0)
        xt = C / (denom + M[:, None])
        return M, xt

    for _ in range(n_outer):
        Mtot, xt = solve_M(f)
        x = xt / xt.sum(1, keepdims=True)
        f = 0.5 * f + 0.5 * np.exp(np.clip(ln_activity(x, beta), -30, 30))
    Mtot, xt = solve_M(f)             # final solve with the final f: mass balance is exact to bisection tolerance
    x = xt / xt.sum(1, keepdims=True)
    w = xt * f * cmc_M
    return {"w": w, "x": x, "M": Mtot, "micellar": Mtot > 0, "f": f}


def mixed_cmc_ideal(alpha, cmc_M):
    """Clint's ideal mixing law, 1/CMC* = sum alpha_i / cmc_i (alpha: mole fractions of total detergent)."""
    return 1.0 / np.sum(alpha / cmc_M, axis=-1)
