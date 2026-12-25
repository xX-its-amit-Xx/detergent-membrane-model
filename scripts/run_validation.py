"""V1-V3: calibrate on Welch 2020, hold out Patterson 2020, check erythrocyte lysis onset. Saves tables+figures."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from detmem.validation import *
from detmem.params import sample_params, take, DET_IDS, param_labels

OUT = ROOT / "results"; (OUT / "tables").mkdir(exist_ok=True, parents=True); (OUT / "figures").mkdir(exist_ok=True, parents=True)
r = run_abc(n=30000, keep=0.01, seed=0)
w, pt, idx = r["welch"], r["patt"], r["post_idx"]
pr, po = r["pred_welch"], r["pred_welch"][r["post_idx"]]
tab = pd.DataFrame({"id": w.dataset_id, "detergent": w.det, "conc_mM": w.conc_mM.round(2), "matrix": w.medium_or_salt,
                    "observed_log10_reduction": w.obs, "observed_is_lower_bound": w.censored,
                    "prior_pred_median": np.median(pr, 0).round(2), "calibrated_pred_median": np.median(po, 0).round(2),
                    "calibrated_p10": np.percentile(po, 10, 0).round(2), "calibrated_p90": np.percentile(po, 90, 0).round(2)})
tab.to_csv(OUT / "tables" / "V1_welch_calibration.csv", index=False)
acc_prior = classify_accuracy(r["pred_patt"], pt.inactivated.values)
acc_post = classify_accuracy(r["pred_patt"][idx], pt.inactivated.values)
v2 = pd.DataFrame({"detergent": pt.det, "conc_mM": pt.conc_mM.round(2), "observed_inactivated": pt.inactivated,
                   "frac_draws_correct_prior": acc_prior.round(3), "frac_draws_correct_calibrated": acc_post.round(3)})
v2.to_csv(OUT / "tables" / "V2_patterson_holdout.csv", index=False)
rows = []
for det, obs_lo, obs_hi, mw in (("triton", 45, 75, 647), ("sds", 1.5, 6.66, 288)):
    c = c50_lysis(sample_params(1500, np.random.default_rng(2), ids=DET_IDS), det)
    c10 = c50_lysis(sample_params(1500, np.random.default_rng(2), ids=DET_IDS), det, level=0.1)
    rows.append({"detergent": det, "model_C10_median_mM": np.nanmedian(c10), "model_C10_p10_mM": np.nanpercentile(c10, 10),
                 "model_C10_p90_mM": np.nanpercentile(c10, 90), "model_C50_median_mM": np.nanmedian(c),
                 "observed_onset_lo_mM": obs_lo / mw, "observed_onset_hi_mM": obs_hi / mw,
                 "C10_over_onset_hi": np.nanmedian(c10) / (obs_hi / mw), "C10_over_onset_lo": np.nanmedian(c10) / (obs_lo / mw),
                 "C50_over_onset_hi_(different_endpoint)": np.nanmedian(c) / (obs_hi / mw),
                 "caveat": "observed units not verified against the paper; do not quote this ratio" if det == "sds" else "onset in ppm converted with the molar mass; units read from the paper's text"})
pd.DataFrame(rows).round(4).to_csv(OUT / "tables" / "V3_hemolysis_onset.csv", index=False)
# posterior summary
labs = param_labels(DET_IDS)
P = r["P"]
summ = []
def add(name, a):
    summ.append({"parameter": name, "prior_median": np.median(a), "calibrated_median": np.median(a[idx]),
                 "prior_p10": np.percentile(a, 10), "prior_p90": np.percentile(a, 90),
                 "cal_p10": np.percentile(a[idx], 10), "cal_p90": np.percentile(a[idx], 90)})
for k in ("a_chol", "a_sm", "T_ord", "nu_env", "s50", "tau", "gamma", "L_host_mM"):
    add(k, P[k])
for k in ("rho", "steric", "rsat", "rsol"):
    for j, d in enumerate(DET_IDS):
        if d in ("triton", "np40", "tween20", "sds"): add(f"{k}[{d}]", P[k][:, j])
pd.DataFrame(summ).round(3).to_csv(OUT / "tables" / "V1_posterior_summary.csv", index=False)
np.save(OUT / "abc_posterior_idx.npy", idx)
# figure
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
x = np.arange(len(w)); ax[0].errorbar(x - .15, np.median(pr, 0), fmt="o", color="#999", label="prior (author-estimated ranges)")
ax[0].errorbar(x + .15, np.median(po, 0), yerr=[np.median(po, 0) - np.percentile(po, 10, 0), np.percentile(po, 90, 0) - np.median(po, 0)], fmt="o", color="#2a9d8f", label="calibrated (10-90%)")
ax[0].scatter(x, w.obs, marker="_", s=300, color="k", label="observed (bars = lower bound)")
ax[0].set_xticks(x); ax[0].set_xticklabels([f"{d}\n{c:.1f} mM" for d, c in zip(w.det, w.conc_mM)], rotation=90, fontsize=7)
ax[0].set_ylabel("log10 reduction of infectivity"); ax[0].legend(fontsize=7); ax[0].set_title("V1 Welch 2020 (calibration set)")
ax[1].bar(np.arange(4) - .2, acc_prior, .4, color="#999", label="prior"); ax[1].bar(np.arange(4) + .2, acc_post, .4, color="#2a9d8f", label="calibrated")
ax[1].set_xticks(range(4)); ax[1].set_xticklabels([f"{d}\n{c:.1f} mM" for d, c in zip(pt.det, pt.conc_mM)], fontsize=8)
ax[1].set_ylim(0, 1.05); ax[1].set_ylabel("fraction of parameter draws that call it right"); ax[1].set_title("V2 Patterson 2020 (replicate of calibration conditions, NOT independent)"); ax[1].legend()
plt.tight_layout(); plt.savefig(OUT / "figures" / "V_validation.png", dpi=130)
print(tab.to_string()); print(v2.to_string()); print(pd.DataFrame(rows).to_string()); print("accepted", len(idx), "of", r["n"])

# ---------------------------------------------------------------- calibration informativeness (critique 2026-12-25)
from scipy.stats import spearmanr
r12 = run_abc(n=30000, keep=0.01, seed=0, cap=12.0)          # looser cap: is the 7.0 cap hiding anything?
po12 = r12["pred_welch"][r12["post_idx"]]
at_cap = (np.median(po, 0) >= 7.0 - 1e-9)
obs = w.obs.values
info = pd.DataFrame({"id": w.dataset_id, "detergent": w.det, "matrix": w.medium_or_salt, "observed": obs,
                     "calibrated_median_cap7": np.median(po, 0).round(2), "calibrated_median_cap12": np.median(po12, 0).round(2),
                     "pred_at_cap7": at_cap, "observed_ge_5.5_treated_as_lower_bound": obs >= 5.5})
info.to_csv(OUT / "tables" / "V1b_calibration_informativeness.csv", index=False)
# distinct predictions: serum rows share one value; a point is "informative" if its calibrated prediction is not at the cap
# and its observed value is not a lower bound >= 5.5 (a lower bound only penalises under-prediction, never over-prediction)
shape_pts = (~at_cap) & (obs < 5.5)
n_dist = len(set(zip(w.det, w.medium_or_salt, w.conc_mM.round(3))))
def width(a, idx_): return np.percentile(a[idx_], 90) - np.percentile(a[idx_], 10)
ps = pd.read_csv(OUT / "tables" / "V1_posterior_summary.csv")
ps["width_ratio_cal_over_prior"] = ((ps.cal_p90 - ps.cal_p10) / (ps.prior_p90 - ps.prior_p10)).round(2)
ps.to_csv(OUT / "tables" / "V1_posterior_summary.csv", index=False)
kap = ps[ps.parameter.isin(["a_chol", "a_sm", "T_ord", "nu_env"])]
rho_s = spearmanr(np.median(po12, 0), obs)
mask_un = (~w.censored.values) & (obs < 5.5)
summary = {"n_points": int(len(w)), "n_predicted_at_cap7": int(at_cap.sum()), "n_observed_ge_5.5": int((obs >= 5.5).sum()),
           "n_distinct_conditions": int(n_dist), "n_points_with_shape_information": int(shape_pts.sum()),
           "n_free_parameters_approx": 60,
           "n_at_cap_with_cap12": int((np.median(po12, 0) >= 12.0 - 1e-9).sum()),
           "spearman_pred_cap12_vs_observed": [float(rho_s.statistic), float(rho_s.pvalue)],
           "n_uncensored_points": int(mask_un.sum()),
           "kappa_params_median_width_ratio_cal_over_prior": float(kap.width_ratio_cal_over_prior.median()),
           "kappa_params_width_ratio": {k: float(v) for k, v in zip(kap.parameter, kap.width_ratio_cal_over_prior)},
           "reading": "calibration cannot constrain the envelope/host selectivity window: most points are saturated lower bounds, "
                      "the three serum rows share one model prediction, and the kappa parameters keep ~their prior width."}
json.dump(summary, open(OUT / "calibration_informativeness.json", "w"), indent=1)
print(json.dumps(summary, indent=1))

# ---------------------------------------------------------------- leave-one-detergent-out replacement for the 'hold-out'
dist_all = r["dist"]; pw = r["pred_welch"]; pp_ = r["pred_patt"]
def dist_excl(det):
    keep = (w.det != det).values
    ww = w[keep]; pred = pw[:, keep]
    return distance(pred, ww.reset_index(drop=True))
loo = []
for j, row in pt.iterrows():
    d = dist_excl(row.det); ii = np.argsort(d)[:300]
    called = (pp_[ii, j] >= 2.0)
    base_prior = ((pp_[:, j] >= 2.0) == row.inactivated).mean()
    loo.append({"detergent": row.det, "observed_inactivated": bool(row.inactivated), "prior_frac_correct": round(float(base_prior), 3),
                "calibrated_all_welch_frac_correct": round(float(acc_post[j]), 3),
                "calibrated_without_this_detergent_frac_correct": round(float((called == row.inactivated).mean()), 3),
                "trivial_baseline_says_inactivated": True, "trivial_baseline_correct": bool(row.inactivated)})
loo = pd.DataFrame(loo)
loo.to_csv(OUT / "tables" / "V2b_patterson_leave_one_detergent_out.csv", index=False)
print(loo.to_string())
