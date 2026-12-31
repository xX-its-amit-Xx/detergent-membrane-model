"""Cookbook 4: override the assumed prior ranges with YOUR measured values (e.g. a CMC you measured by tensiometry)
and see how the answer changes. Run: python cookbook/04_use_your_own_measurements.py"""
import sys; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
from detmem.params import sample_params, DET_IDS
from detmem.api import score_mixture

P = sample_params(200, np.random.default_rng(0))
base = score_mixture({"triton": 1}, 8.0, P=P)
j = DET_IDS.index("triton")
P2 = {k: (v.copy() if hasattr(v, "copy") else v) for k, v in P.items()}
P2["cmc0_M"][:, j] = 0.30e-3                        # your measured CMC (M), same for all draws
P2["rsat"][:, j] = np.random.default_rng(1).uniform(0.55, 0.65, 200)  # your measured Rsat, narrower than the prior
mine = score_mixture({"triton": 1}, 8.0, P=P2)
for k in ("lysis_mean", "lysis_p10", "lysis_p90", "keep_mean", "p_success"):
    print(f"{k:12s} prior {base[k]:.3f}   with your numbers {mine[k]:.3f}")
