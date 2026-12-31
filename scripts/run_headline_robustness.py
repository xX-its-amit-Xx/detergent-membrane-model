"""How conditional is the headline? (critique 2026-12-25, items 8, 9, 10)

1. Selection on one set of prior draws (first half), evaluation on an UNTOUCHED second half: best mixture, best single,
   median candidate, and the PAIRED per-draw difference (common random numbers) with a bootstrap interval.
2. Sensitivity of the headline probability to the author-estimated prior ranges: widen / narrow / shift groups of
   ranges and switch single assumptions off, then re-evaluate the same candidates.
The numbers are fractions of simulated parameter draws under assumed prior ranges, not probabilities that a lab mixture works.
python scripts/run_headline_robustness.py"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from detmem import params as PM
from detmem.params import sample_params, DET_IDS
from detmem.score import evaluate, ConditionBatch

T = ROOT / "results" / "tables"
SC = {"influenza_25C": ("mdck_apical", "influenza_virion", 25.0), "hiv_vs_wholecell_25C": ("mt4_cell", "hiv1_virion", 25.0)}
N = 1000; SEED = 9001
GROUP = ["a_chol", "a_sm", "T_ord", "T_width", "s_min", "nu_env", "s50", "tau", "gamma", "L_host_mM"]
_orig = PM._mem.copy()


def set_ranges(f=None):
    PM._mem.loc[:, ["lo", "hi"]] = _orig[["lo", "hi"]].values
    if f: f(PM._mem)


def widen(factor, names=GROUP):
    def f(m):
        for k in names:
            lo, hi, log = _orig.loc[k, "lo"], _orig.loc[k, "hi"], _orig.loc[k, "dist"] == "loguniform"
            if log:
                c = np.sqrt(lo * hi); r = (hi / lo) ** factor; m.loc[k, ["lo", "hi"]] = [c / np.sqrt(r), c * np.sqrt(r)]
            else:
                c = (lo + hi) / 2; h = (hi - lo) / 2 * factor; m.loc[k, ["lo", "hi"]] = [c - h, c + h]
    return f


def scale_range(names, s):  # multiply both bounds
    def f(m):
        for k in names: m.loc[k, ["lo", "hi"]] = _orig.loc[k, ["lo", "hi"]].values * s
    return f


def fixed(k, v):
    def f(m): m.loc[k, ["lo", "hi"]] = [v, v]
    return f


def setr(k, lo, hi):
    def f(m): m.loc[k, ["lo", "hi"]] = [lo, hi]
    return f


def chain(*fs):
    def f(m):
        for g in fs: g(m)
    return f


VARIANTS = {  # name -> (range edit, beta scale)
    "baseline (author-estimated ranges)": (None, 1.0),
    "membrane/leak/sink ranges 0.5x as wide": (widen(0.5), 1.0),
    "membrane/leak/sink ranges 2x as wide": (widen(2.0), 1.0),
    "no protein-lattice term (nu_env = 1)": (fixed("nu_env", 1.0), 1.0),
    "stiffer lattice (nu_env 1.0-3.0)": (setr("nu_env", 1.0, 3.0), 1.0),
    "cholesterol/sphingomyelin effect 0.5x (a_chol, a_sm)": (scale_range(["a_chol", "a_sm"], 0.5), 1.0),
    "cholesterol/sphingomyelin effect 1.5x (a_chol, a_sm)": (scale_range(["a_chol", "a_sm"], 1.5), 1.0),
    "host sink 0.3x lipid": (scale_range(["L_host_mM"], 0.3), 1.0),
    "host sink 3x lipid": (scale_range(["L_host_mM"], 3.0), 1.0),
    "no mixing synergy (all beta = 0)": (None, 0.0),
    "mixing synergy 2x stronger (beta x2)": (None, 2.0),
}


def draws(f, bscale):
    set_ranges(f)
    P = sample_params(N, np.random.default_rng(SEED))
    P["beta0"] = P["beta0"] * bscale
    set_ranges(None)
    return P


THRESHOLDS = {"lenient (lysis >= 0.7, preserved >= 0.5)": (.7, .5), "as published here (0.8, 0.6)": (.8, .6), "strict (0.9, 0.8)": (.9, .8)}


def success(P, cand, host, env, Tc, lt=.8, kt=.6):
    n = P["rsat"].shape[0]
    frac = np.array([cand["f_" + x] for x in DET_IDS])
    C = np.tile(frac * cand["total_mM"], (n, 1))
    r = evaluate(ConditionBatch.make(C, Tc, 0.15), P, env_name=env, host_name=host)
    return ((r["host_lysis"] >= lt) & (r["preserve_enveloped"] >= kt))


def paired_ci(a, b, rng, B=2000):
    d = a.astype(float) - b.astype(float); n = len(d)
    bs = [d[rng.integers(0, n, n)].mean() for _ in range(B)]
    return d.mean(), np.percentile(bs, 2.5), np.percentile(bs, 97.5)


rows, trows, out = [], [], {}
WK = ROOT / "results" / "work"
rv = pd.read_csv(WK / "revalidated_winners.csv")
rng = np.random.default_rng(1)
for sc, (host, env, Tc) in SC.items():
    s = pd.read_csv(WK / f"search_{sc}.csv")
    q = rv[rv.scenario == sc][["mixture", "total_mM", "n_components"]].drop_duplicates()
    cands = []
    for _, c in q.iterrows():
        m = s[(s.mixture == c.mixture) & (np.isclose(s.total_mM, c.total_mM, rtol=1e-3))].iloc[0]
        cands.append(m)
    cands = pd.DataFrame(cands).drop_duplicates(["mixture", "total_mM"]).reset_index(drop=True)
    Pb = draws(None, 1.0)
    half = N // 2
    S = np.array([success(PM.take(Pb, np.arange(half)), c, host, env, Tc) for _, c in cands.iterrows()])      # selection half
    E = np.array([success(PM.take(Pb, np.arange(half, N)), c, host, env, Tc) for _, c in cands.iterrows()])    # untouched half
    p_sel, p_ev = S.mean(1), E.mean(1)
    multi = (cands.n_components >= 2).values
    bi_m = np.where(multi)[0][np.argmax(p_sel[multi])]; bi_s = np.where(~multi)[0][np.argmax(p_sel[~multi])]
    dm, lo, hi = paired_ci(E[bi_m], E[bi_s], rng)
    out[sc] = {"n_candidates": int(len(cands)), "selection_draws": half, "untouched_draws": N - half,
               "best_candidate_on_selection_half": float(p_sel.max()), "same_candidate_on_untouched_half": float(p_ev[np.argmax(p_sel)]),
               "median_candidate_untouched": float(np.median(p_ev)), "min_candidate_untouched": float(p_ev.min()),
               "best_mixture_untouched": float(p_ev[bi_m]), "best_single_untouched": float(p_ev[bi_s]),
               "paired_diff_mixture_minus_single": [float(dm), float(lo), float(hi)],
               "note": "fractions of simulated parameter draws under author-estimated prior ranges; paired over common draws"}
    for name, (f, bs) in VARIANTS.items():
        P = draws(f, bs); P2 = PM.take(P, np.arange(half, N))
        pv = np.array([success(P2, c, host, env, Tc).mean() for _, c in cands.iterrows()])
        rows.append({"scenario": sc, "variant": name, "fixed_candidate_(selected_in_baseline)": round(float(pv[np.argmax(p_sel)]), 3),
                     "best_of_candidates_(optimistic)": round(float(pv.max()), 3), "median_candidate": round(float(np.median(pv)), 3),
                     "best_single": round(float(pv[~multi].max()), 3), "best_mixture": round(float(pv[multi].max()), 3)})
    for tn, (lt, kt) in THRESHOLDS.items():   # success thresholds were the author's choice: vary them on the untouched half, candidates fixed
        P2 = PM.take(Pb, np.arange(half, N))
        pv = np.array([success(P2, c, host, env, Tc, lt, kt).mean() for _, c in cands.iterrows()])
        trows.append({"scenario": sc, "threshold_choice": tn, "fixed_candidate_(selected_in_baseline)": round(float(pv[np.argmax(p_sel)]), 3),
                      "median_candidate": round(float(np.median(pv)), 3), "best_single": round(float(pv[~multi].max()), 3), "best_mixture": round(float(pv[multi].max()), 3)})
pd.DataFrame(trows).to_csv(T / "R2_threshold_sensitivity.csv", index=False)
sens = pd.DataFrame(rows); sens.to_csv(T / "R1_headline_prior_sensitivity.csv", index=False)
for sc in SC:
    q = sens[sens.scenario == sc]
    out[sc]["sensitivity_range_best_of_candidates"] = [float(q["best_of_candidates_(optimistic)"].min()), float(q["best_of_candidates_(optimistic)"].max())]
    out[sc]["sensitivity_range_fixed_candidate"] = [float(q["fixed_candidate_(selected_in_baseline)"].min()), float(q["fixed_candidate_(selected_in_baseline)"].max())]
json.dump(out, open(ROOT / "results" / "headline_robustness.json", "w"), indent=1)
# headline.json: the single reconciled summary (held-out numbers first), generated here, never edited by hand. No compositions or mM totals.
fd = json.load(open(ROOT / "results" / "headline_fresh_draws.json"))
hl = {"_thresholds": "success = lysis >= 0.8 and preserved >= 0.6 (author choice, NOT varied in the headline; see results/tables/R2_threshold_sensitivity.csv for 0.7/0.5 and 0.9/0.8)", "_warning": "Model-level summary: fractions of simulated parameter draws under author-estimated prior ranges, NOT a formulation or recipe, NOT probabilities that a lab mixture works. Candidate compositions and totals are deliberately not written here.",
      "held_out_headline": {"_how": "candidates chosen on the first 500 prior draws, scored on the untouched other 500 (this is the number quoted in the README and dashboard)", **out},
      "fresh_draw_reevaluation": {"_how": "same kind of winner re-scored on 300 fresh prior or 204 calibrated draws; a different draw set, so values differ from held_out_headline (best of 11-12 candidates there, 22-23 here)", **{k: v for k, v in fd.items() if not k.startswith("_")}}}
json.dump(hl, open(ROOT / "results" / "headline.json", "w"), indent=1)
print(json.dumps(out, indent=1)); print(sens.to_string())
