"""Precompute the lookup grid behind the dashboard's slider explorer: every pair of detergents (plus the single ends),
9 ratios, 20 total concentrations, 3 temperatures, Monte Carlo summaries under two parameter sets (literature priors and
ABC-calibrated). Output: results/explorer_grid.json (about 1 MB). Skips if present (use --force)."""
import sys, json, argparse, itertools, time
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from detmem.params import DET_IDS, sample_params, take
from detmem.score import evaluate, ConditionBatch
from detmem import optimize as O
ap = argparse.ArgumentParser(); ap.add_argument("--force", action="store_true"); ap.add_argument("--n-mc", type=int, default=48)
a = ap.parse_args()
out = ROOT / "results" / "explorer_grid.json"
if out.exists() and not a.force:
    print("skip"); sys.exit(0)
from detmem.validation import run_abc
r = run_abc(n=30000, keep=0.01, seed=0)
sets = {"prior": sample_params(a.n_mc, np.random.default_rng(21)), "calibrated": take(r["P"], r["post_idx"][:a.n_mc])}
ratios = np.linspace(0, 1, 9); concs = np.logspace(0, 1.7, 20); Ts = [4.0, 25.0, 37.0]
pairs = list(itertools.combinations(range(len(DET_IDS)), 2))
rows = []
for (i, j) in pairs:
    for rt in ratios:
        for c in concs:
            f = np.zeros(len(DET_IDS)); f[i] = 1 - rt; f[j] = rt
            rows.append((f, c))
F = np.array([x[0] for x in rows]); C = np.array([x[1] for x in rows])
res = {"det_ids": DET_IDS, "ratios": ratios.tolist(), "conc_mM": concs.round(4).tolist(), "T": Ts,
       "pairs": [[DET_IDS[i], DET_IDS[j]] for i, j in pairs], "fields": ["lysis_p10", "lysis_med", "lysis_p90", "env_med", "capsid_med", "keep_med"], "data": {}}
t0 = time.time()
for name, PS in sets.items():
    res["data"][name] = {}
    for T in Ts:
        m = len(F); Sn = PS["rsat"].shape[0]
        L = np.zeros((m, Sn)); E = np.zeros((m, Sn)); K = np.zeros((m, Sn)); Cc = np.zeros((m, Sn))
        for s in range(Sn):
            Ps = O._tile(take(PS, slice(s, s + 1)), m)
            rr = evaluate(ConditionBatch.make(F * C[:, None], T, 0.15), Ps)
            L[:, s] = rr["host_lysis"]; E[:, s] = rr["env_integrity"]; Cc[:, s] = rr["capsid_integrity"]; K[:, s] = rr["preserve_enveloped"]
        arr = np.stack([np.percentile(L, 10, 1), np.median(L, 1), np.percentile(L, 90, 1), np.median(E, 1), np.median(Cc, 1), np.median(K, 1)], 1)
        res["data"][name][str(int(T))] = np.round(arr, 3).reshape(len(pairs), len(ratios), len(concs), 6).tolist()
        print(name, T, round(time.time() - t0), "s", flush=True)
out.write_text(json.dumps(res, separators=(",", ":")))
print("wrote", out, out.stat().st_size // 1024, "KB")
