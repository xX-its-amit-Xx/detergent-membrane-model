"""Cookbook 1: how does one mixture score, with uncertainty?
Run: python cookbook/01_score_one_mixture.py"""
import sys; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from detmem.api import score_mixture

for name, mix in {"Triton alone": {"triton": 1}, "Tween 20 alone": {"tween20": 1}, "Triton + Tween 20 (70:30)": {"triton": .7, "tween20": .3},
                  "SDS alone": {"sds": 1}}.items():
    r = score_mixture(mix, total_mM=8.0, T_C=25, salt_M=0.15, n_mc=200, seed=0)
    print(f"{name:28s} host lysis {r['lysis_mean']:.2f} [{r['lysis_p10']:.2f}-{r['lysis_p90']:.2f}]   "
          f"kept (min of envelope, capsid) {r['keep_mean']:.2f} [{r['keep_p10']:.2f}-{r['keep_p90']:.2f}]   P(success) {r['p_success']:.2f}")
print("\nBrackets are the 10th-90th percentile across 200 draws from the author-estimated prior ranges, not measurement error.")
