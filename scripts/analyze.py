"""Post-processing: honest re-evaluation of the winners on FRESH parameter draws (winner's curse), single vs mixture,
scenario comparison, and the unprompted analyses. Writes results/tables/*.csv and results/headline_fresh_draws.json."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from detmem.params import DET_IDS, sample_params, take, midpoint_params
from detmem.score import evaluate, ConditionBatch
from detmem import optimize as O
from detmem.validation import run_abc
T = ROOT / "results" / "tables"; WK = ROOT / "results" / "work"; WK.mkdir(exist_ok=True)
SC = {"influenza_25C": ("mdck_apical", "influenza_virion", 25.0, "enveloped"), "influenza_4C": ("mdck_apical", "influenza_virion", 4.0, "enveloped"),
      "influenza_37C": ("mdck_apical", "influenza_virion", 37.0, "enveloped"), "hiv_vs_wholecell_25C": ("mt4_cell", "hiv1_virion", 25.0, "enveloped"),
      "no_enrichment_25C": ("mdck_apical", "no_enrichment", 25.0, "enveloped"), "no_enrichment_nu1_25C": ("mdck_apical", "no_enrichment", 25.0, "enveloped"),
      "capsid_only_25C": ("mdck_apical", "influenza_virion", 25.0, "capsid")}
r = run_abc(n=30000, keep=0.01, seed=0)
fresh = {"prior": sample_params(300, np.random.default_rng(777)), "calibrated": take(r["P"], r["post_idx"][96:300])}
def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - h) / d, (c + h) / d
rows = []
for sc, (host, env, Tc, kind) in SC.items():
    f = WK / f"search_{sc}.csv"
    if not f.exists(): continue
    s = pd.read_csv(f)
    for ps in ("prior", "calibrated"):
        d = s[s.param_set == ps]
        # candidates: best 5 by relaxed success, best single by relaxed success, best by p_success
        cands = pd.concat([d.sort_values("p_success_relaxed", ascending=False).head(5),
                           d[d.n_components == 1].sort_values("p_success_relaxed", ascending=False).head(4),
                           d.sort_values("p_success", ascending=False).head(2), d.sort_values("margin_p10", ascending=False).head(1)]).drop_duplicates(["mixture", "total_mM"])
        PS = fresh[ps]
        if sc.endswith("nu1_25C"): PS = {k: (np.ones_like(v) if k == "nu_env" else v) for k, v in PS.items()}
        n = PS["rsat"].shape[0]
        for _, c in cands.iterrows():
            frac = np.array([c["f_" + x] for x in DET_IDS])
            Pm = O._tile(PS, 1) if False else PS
            Cm = np.tile(frac * c.total_mM, (n, 1))
            res = evaluate(ConditionBatch.make(Cm, Tc, 0.15), PS, env_name=env, host_name=host)
            K = res["preserve_enveloped"] if kind == "enveloped" else res["preserve_capsid_only"]; L = res["host_lysis"]
            def pr(lt, kt):
                k = int(((L >= lt) & (K >= kt)).sum()); lo, hi = wilson(k, n); return k / n, lo, hi
            a = pr(.9, .8); b = pr(.8, .6)
            rows.append({"scenario": sc, "param_set": ps, "mixture": c.mixture, "total_mM": c.total_mM, "n_components": c.n_components,
                         "search_p_success": c.p_success, "fresh_p_success": a[0], "fresh_lo": a[1], "fresh_hi": a[2],
                         "search_p_relaxed": c.p_success_relaxed, "fresh_p_relaxed": b[0], "fresh_relaxed_lo": b[1], "fresh_relaxed_hi": b[2],
                         "fresh_lysis_mean": L.mean(), "fresh_keep_mean": K.mean(), "n_fresh_draws": n})
rv = pd.DataFrame(rows); rv.round(4).to_csv(WK / "revalidated_winners.csv", index=False)

# --- unprompted analyses (mid-range parameters unless stated)
P0 = midpoint_params(); out = {}
def run(frac, tot, Tc=25.0, Lh=None, P=P0, env="influenza_virion"):
    P = {k: (v.copy() if hasattr(v, "copy") else v) for k, v in P.items()}
    if Lh is not None: P["L_host_mM"] = np.array([Lh])
    C = np.array([[frac.get(i, 0) * tot for i in DET_IDS]])
    return evaluate(ConditionBatch.make(C, Tc, .15), P, env_name=env)
# H: SDS rescued by mixing with a nonionic (mixed micelle lowers SDS monomer)
h = []
for tot in (5.0, 10.0, 20.0):
    for mix in ({"sds": 1}, {"sds": .5, "triton": .5}, {"sds": .25, "triton": .75}):
        r_ = run(mix, tot)
        h.append({"dose_level": {5.0: "low", 10.0: "mid", 20.0: "high"}[tot], "sds_share_with_octylphenol_nonionic": f"{mix['sds']*100:.0f}%", "capsid_integrity": r_["capsid_integrity"][0],
                  "sds_monomer_mM_total_monomer": r_["monomer_mM"][0], "host_lysis": r_["host_lysis"][0], "env_integrity": r_["env_integrity"][0]})
pd.DataFrame(h).round(3).to_csv(T / "U1_sds_nonionic_rescue.csv", index=False)
# I: optimum Triton concentration vs host lipid load
il = []
for Lh in (0.5, 1, 2, 4, 8, 16):
    best = None
    for tot in np.logspace(-0.5, 2, 60):
        r_ = run({"triton": 1}, tot, Lh=Lh); sc_ = min(r_["host_lysis"][0], r_["preserve_enveloped"][0])
        if best is None or sc_ > best[0]: best = (sc_, tot, r_["host_lysis"][0], r_["preserve_enveloped"][0])
    il.append({"host_lipid_mM": Lh, "best_min_score": best[0], "lysis": best[2], "keep": best[3]})  # optimum amount deliberately not written out: linear-sink algebra, not a number to use
pd.DataFrame(il).round(3).to_csv(T / "U2_lipid_load_optimum.csv", index=False)
# J: kappa table at 4, 25, 37 C for each detergent
from detmem.score import kappa
from detmem.params import load_compositions
comp = load_compositions(); hh = tuple(comp.loc["mdck_apical", ["x_chol", "x_sm"]]); ee = tuple(comp.loc["influenza_virion", ["x_chol", "x_sm"]])
kr = []
for Tc in (4, 25, 37):
    Pk = midpoint_params(); Pk["steric"] = np.ones_like(Pk["steric"])
    ke = kappa(Pk, np.array([float(Tc)]), ee, hh, env=True)[0]; kh = kappa(Pk, np.array([float(Tc)]), hh, hh, env=False)[0]
    for j, d in enumerate(DET_IDS): kr.append({"T_C": Tc, "detergent": d, "kappa_env_over_host": ke[j] / kh[j]})
pd.DataFrame(kr).round(3).to_csv(T / "U3_kappa_ratio.csv", index=False)
# model-level headline summary: classes, ranks and fractions of simulated draws only (no compositions, no mM totals)
CLS = {"triton": "octylphenol nonionic", "np40": "octylphenol nonionic", "tween20": "polysorbate nonionic", "tween80": "polysorbate nonionic", "chaps": "zwitterionic", "doc": "bile salt", "sds": "anionic", "sarkosyl": "anionic", "og": "glycoside", "digitonin": "steroidal glycoside"}
def cls_label(m):
    parts = sorted({CLS[x.split(" ")[0]] for x in m.split(" + ")}); n = len(m.split(" + "))
    return ("single: " if n == 1 else f"{n}-component: ") + " + ".join(parts)
hl = {"_warning": "Model-level summary only: fractions of simulated parameter draws under author-estimated prior ranges, NOT a formulation or recipe, NOT probabilities that a lab mixture works. Candidate compositions and totals are deliberately not written here. best_* is the maximum over several candidates on the same draws (still selected on); median_candidate_* shows a typical candidate."}
for sc in SC:
    sub = rv[(rv.scenario == sc)]
    if sub.empty: continue
    for ps in ("prior", "calibrated"):
        q = sub[sub.param_set == ps]
        best = q.sort_values("fresh_p_relaxed", ascending=False).iloc[0]
        single = q[q.n_components == 1].sort_values("fresh_p_relaxed", ascending=False)
        hl[f"{sc}|{ps}"] = {"best_candidate_class": cls_label(best.mixture), "best_fresh_p_relaxed": float(best.fresh_p_relaxed),
                            "best_fresh_p_strict": float(best.fresh_p_success), "best_single_class": (cls_label(single.iloc[0].mixture) if len(single) else None),
                            "best_single_fresh_p_relaxed": (float(single.iloc[0].fresh_p_relaxed) if len(single) else None),
                            "n_candidates_reevaluated": int(len(q)), "median_candidate_fresh_p_relaxed": float(q.fresh_p_relaxed.median()),
                            "fresh_lysis_mean": float(best.fresh_lysis_mean), "fresh_keep_mean": float(best.fresh_keep_mean)}
json.dump(hl, open(ROOT / "results" / "headline_fresh_draws.json", "w"), indent=1)
print(rv.groupby(["scenario", "param_set"]).apply(lambda g: g.sort_values("fresh_p_relaxed", ascending=False).head(1)[["mixture", "total_mM", "fresh_p_success", "fresh_p_relaxed", "fresh_lysis_mean", "fresh_keep_mean"]]).to_string())
