"""Mixture search: nominal screen of every single/pair/triple (+ random 10-component) mixture over a concentration
grid, then Monte Carlo (shared parameter draws) on the best candidates; Pareto front; scenario comparison.
Outputs results/work/search_<scenario>.csv and pareto_<scenario>.csv. Skips scenarios already done (use --force)."""
import sys, time, argparse
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from detmem.optimize import (structured_candidates, random_candidates, _expand, run_eval, pareto_mask, mc_summary,
                             label_mixture, CONC_GRID_mM, LYSIS_TARGET, KEEP_TARGET)
from detmem.params import midpoint_params, sample_params, take, DET_IDS

SCEN = {  # name: (host, envelope, T_C, salt_M, kind)
    "influenza_25C": ("mdck_apical", "influenza_virion", 25.0, 0.15, "enveloped"),
    "influenza_4C": ("mdck_apical", "influenza_virion", 4.0, 0.15, "enveloped"),
    "influenza_37C": ("mdck_apical", "influenza_virion", 37.0, 0.15, "enveloped"),
    "hiv_vs_wholecell_25C": ("mt4_cell", "hiv1_virion", 25.0, 0.15, "enveloped"),
    "no_enrichment_25C": ("mdck_apical", "no_enrichment", 25.0, 0.15, "enveloped"),
    "no_enrichment_nu1_25C": ("mdck_apical", "no_enrichment", 25.0, 0.15, "enveloped"),  # also nu_env = 1: envelope identical to host
    "capsid_only_25C": ("mdck_apical", "influenza_virion", 25.0, 0.15, "capsid"),
}
OUT = ROOT / "results" / "work"; OUT.mkdir(parents=True, exist_ok=True)
ap = argparse.ArgumentParser(); ap.add_argument("--force", action="store_true"); ap.add_argument("--only", default=None)
ap.add_argument("--n-mc", type=int, default=96); ap.add_argument("--n-cand", type=int, default=1800)
a = ap.parse_args()

rng = np.random.default_rng(2026)
cand = np.vstack([structured_candidates(step=0.1, max_k=3), random_candidates(2500, rng)])
F, c = _expand(cand, CONC_GRID_mM)
idx_post = np.load(ROOT / "results" / "abc_posterior_idx.npy") if (ROOT / "results" / "abc_posterior_idx.npy").exists() else None
# parameter sets for Monte Carlo: (a) literature priors, (b) ABC-calibrated posterior (see run_validation.py)
PS_prior = sample_params(a.n_mc, np.random.default_rng(11))
if idx_post is not None:
    from detmem.validation import run_abc
    r = run_abc(n=30000, keep=0.01, seed=0)
    PS_cal = take(r["P"], r["post_idx"][:a.n_mc])
else:
    PS_cal = None

for name, (host, env, T, salt, kind) in SCEN.items():
    if a.only and name != a.only: continue
    f_out = OUT / f"search_{name}.csv"
    if f_out.exists() and not a.force:
        print("skip", name); continue
    t0 = time.time()
    import detmem.score as S
    # nominal screen (midpoint parameters)
    P0 = midpoint_params()
    import detmem.optimize as O
    def nominal():
        res = {}
        n = len(F); ch = 20000
        Ls, Ks = [], []
        for s in range(0, n, ch):
            sl = slice(s, s + ch)
            Pn = O._tile(P0, len(F[sl]))
            rr = S.evaluate(S.ConditionBatch.make(F[sl] * c[sl, None], T, salt), Pn, env_name=env, host_name=host)
            Ls.append(rr["host_lysis"]); Ks.append(rr["preserve_enveloped"] if kind == "enveloped" else rr["preserve_capsid_only"])
        return np.concatenate(Ls), np.concatenate(Ks)
    L0, K0 = nominal()
    mm = np.minimum(L0, K0)
    pm = pareto_mask(np.c_[L0, K0])
    nsp = (F > 0).sum(1)
    pf = np.where(pm)[0]; pf = pf[np.argsort(-mm[pf])[:600]]
    pick = set(pf) | set(np.argsort(-mm)[: a.n_cand // 2]) | set(np.where(nsp == 1)[0])
    # near-front band: strong lysis candidates sorted by keep
    band = np.where(L0 > 0.8)[0]; pick |= set(band[np.argsort(-K0[band])[: a.n_cand // 3]])
    pick = np.array(sorted(pick))
    print(name, "candidates", len(F), "-> MC on", len(pick), flush=True)
    rows = []
    for tag, PS in (("prior", PS_prior), ("calibrated", PS_cal)):
        if PS is None: continue
        if name.endswith("nu1_25C"):
            PS = {k: (np.ones_like(v) if k == "nu_env" else v) for k, v in PS.items()}
        import inspect
        # mc_summary uses default host; pass names through evaluate via env_name only -> patch host
        df = None
        m = len(pick); Sn = PS["rsat"].shape[0]
        Lm = np.zeros((m, Sn)); Km = np.zeros((m, Sn)); Em = np.zeros((m, Sn)); Cm = np.zeros((m, Sn))
        for s in range(Sn):
            Ps = O._tile(take(PS, slice(s, s + 1)), m)
            rr = S.evaluate(S.ConditionBatch.make(F[pick] * c[pick, None], T, salt), Ps, env_name=env, host_name=host)
            Lm[:, s] = rr["host_lysis"]; Em[:, s] = rr["env_integrity"]; Cm[:, s] = rr["capsid_integrity"]
            Km[:, s] = rr["preserve_enveloped"] if kind == "enveloped" else rr["preserve_capsid_only"]
        ok = (Lm >= LYSIS_TARGET) & (Km >= KEEP_TARGET)
        d = pd.DataFrame({"param_set": tag, "total_mM": c[pick], "mixture": [label_mixture(F[i]) for i in pick],
                          "n_components": nsp[pick], "lysis_mean": Lm.mean(1), "lysis_p10": np.percentile(Lm, 10, axis=1),
                          "keep_mean": Km.mean(1), "keep_p10": np.percentile(Km, 10, axis=1), "env_mean": Em.mean(1),
                          "capsid_mean": Cm.mean(1), "p_success": ok.mean(1),
                          "p_success_relaxed": ((Lm >= 0.8) & (Km >= 0.6)).mean(1),
                          "p_success_strict": ((Lm >= 0.95) & (Km >= 0.9)).mean(1),
                          "p_selective": ((Lm >= 0.8) & (Km >= 0.8)).mean(1),
                          "margin_p10": np.percentile(np.minimum(Lm, Km), 10, axis=1)})
        for j, dn in enumerate(DET_IDS): d["f_" + dn] = F[pick][:, j].round(3)
        d["nominal_lysis"] = L0[pick]; d["nominal_keep"] = K0[pick]
        d["pareto_mean"] = pareto_mask(np.c_[d.lysis_mean, d.keep_mean])
        rows.append(d)
    out = pd.concat(rows, ignore_index=True)
    out.to_csv(f_out, index=False)
    out[out.pareto_mean].sort_values(["param_set", "lysis_mean"], ascending=[True, False]).to_csv(OUT / f"pareto_{name}.csv", index=False)
    print(name, "done", round(time.time() - t0), "s")
