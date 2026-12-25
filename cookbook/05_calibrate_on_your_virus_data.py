"""Cookbook 5: calibrate the model on a table of (detergent, mM, log10 reduction) using rejection ABC.
Run: python cookbook/05_calibrate_on_your_virus_data.py   (uses the public Welch 2020 rows as the example table)"""
import sys; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
from detmem.validation import run_abc, distance

r = run_abc(n=6000, keep=0.02, seed=3)
print("accepted", len(r["post_idx"]), "of", r["n"], " | best RMSE", r["dist"].min().round(2), " median prior RMSE", np.median(r["dist"]).round(2))
for k in ("a_chol", "a_sm", "nu_env", "s50"):
    print(f"{k:8s} prior median {np.median(r['P'][k]):.2f}  calibrated median {np.median(r['P'][k][r['post_idx']]):.2f}")
