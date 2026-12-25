"""Cookbook 2: the concentration window. Lysis rises with detergent; so does damage to the envelope.
Where (if anywhere) do they separate? Run: python cookbook/02_concentration_window.py"""
import sys; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
from detmem.api import concentration_sweep

mix = {"np40": .7, "og": .3}
d = concentration_sweep(mix, grid_mM=np.logspace(0, 1.6, 12), T_C=25, n_mc=150)
print(d[["total_mM", "lysis_mean", "envelope_mean", "capsid_mean", "keep_mean", "p_success"]].round(3).to_string(index=False))
best = d.loc[d.p_success.idxmax()]
print(f"\nBest total concentration for this mixture in the model: {best.total_mM:.1f} mM (P(success) = {best.p_success:.2f}).")
print("Read the table: a window exists only where lysis_mean is high while envelope_mean has not yet fallen.")
