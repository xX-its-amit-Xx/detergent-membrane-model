"""Five summary figures drawn ONLY from files in results/ (json and csv tables); no model runs, no new numbers.
Output: results/figures/G1..G5 (dashboard/build.py copies them). python scripts/make_dashboard_figures.py"""
import json, textwrap
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "results"; T = R / "tables"; FIG = R / "figures"; FIG.mkdir(parents=True, exist_ok=True)
GREEN, ORANGE, BLUE, GREY, RED, INK = "#1f7a6e", "#d98a1f", "#3a6ea5", "#8a9099", "#c8553d", "#222"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.titleweight": "bold", "axes.titlesize": 11})
def save(fig, name):
    fig.tight_layout(); fig.savefig(FIG / name, dpi=130); plt.close(fig)

# G1 headline: median vs best candidate on untouched draws, with the sensitivity range
rb = json.load(open(R / "headline_robustness.json"))
fig, ax = plt.subplots(figsize=(7.2, 3.3))
labs = {"influenza_25C": "influenza-like envelope", "hiv_vs_wholecell_25C": "HIV-like envelope"}
for i, (k, lab) in enumerate(labs.items()):
    d = rb[k]; y = 1 - i
    ax.barh(y + .17, 100 * d["median_candidate_untouched"], .32, color=BLUE, label="typical (median) candidate" if i == 0 else None)
    ax.barh(y - .17, 100 * d["same_candidate_on_untouched_half"], .32, color=GREEN, label="best candidate" if i == 0 else None)
    lo, hi = d["sensitivity_range_best_of_candidates"]
    ax.plot([100 * lo, 100 * hi], [y - .17, y - .17], color=INK, lw=1.2); ax.plot([100 * lo] * 2, [y - .27, y - .07], color=INK, lw=1.2); ax.plot([100 * hi] * 2, [y - .27, y - .07], color=INK, lw=1.2)
    ax.text(100 * d["median_candidate_untouched"] + 1, y + .17, f"{100*d['median_candidate_untouched']:.1f} %", va="center", fontsize=9)
    ax.text(100 * hi + 1, y - .17, f"range {100*lo:.0f}-{100*hi:.0f} %", va="center", fontsize=9)
ax.set_yticks([1, 0]); ax.set_yticklabels([labs[k] for k in labs]); ax.set_xlim(0, 80)
ax.set_xlabel("% of untouched simulated draws reaching the relaxed target")
ax.set_title("Headline: share of draws reaching the target"); ax.legend(frameon=False, loc="upper right", fontsize=8)
fig.text(.01, .005, "Source: results/headline_robustness.json (500 selection + 500 untouched draws). Whisker = range when assumed ranges change.", fontsize=7, color=GREY)
fig.subplots_adjust(left=.27, bottom=.2, right=.97); fig.savefig(FIG / "G1_headline.png", dpi=130); plt.close(fig)

# G2 how conditional: best-of-candidates by assumption change
r1 = pd.read_csv(T / "R1_headline_prior_sensitivity.csv")
col = "best_of_candidates_(optimistic)"
fig, axs = plt.subplots(1, 2, figsize=(10, 6), sharex=True)
for a, sc, title in zip(axs, ["influenza_25C", "hiv_vs_wholecell_25C"], ["influenza-like", "HIV-like"]):
    d = r1[r1.scenario == sc].reset_index(drop=True)
    cl = [GREEN if i == 0 else (RED if v < .05 else BLUE) for i, v in enumerate(d[col])]
    a.barh(range(len(d)), 100 * d[col], color=cl); a.set_yticks(range(len(d)))
    a.set_yticklabels([textwrap.fill(v, 30) for v in d.variant] if a is axs[0] else [""] * len(d), fontsize=7.5); a.invert_yaxis(); a.set_title(title)
    for i, v in enumerate(d[col]): a.text(100 * v + .6, i, f"{100*v:.0f}", va="center", fontsize=7.5)
    a.set_xlabel("best candidate, % of untouched draws")
fig.text(.01, .005, "Source: results/tables/R1_headline_prior_sensitivity.csv. Green = baseline; red = under 5 % (the lattice term removed).", fontsize=7, color=GREY)
fig.tight_layout(rect=(0, .03, 1, 1)); fig.savefig(FIG / "G2_conditionality.png", dpi=130, bbox_inches="tight"); plt.close(fig)

# G3 calibration informativeness: observed vs model prediction at the assay cap
v = pd.read_csv(T / "V1b_calibration_informativeness.csv")
fig, ax = plt.subplots(figsize=(7.2, 3.8)); x = np.arange(len(v))
ax.bar(x - .2, v.observed, .4, color=INK, label="observed log10 reduction (some are lower bounds)")
ax.bar(x + .2, v.calibrated_median_cap7, .4, color=[RED if c else GREEN for c in v.pred_at_cap7], label="calibrated model (red = at the cap)")
ax.axhline(7, color=GREY, ls="--", lw=.8); ax.text(len(v) - .5, 7.15, "assay cap 7", ha="right", fontsize=8, color=GREY)
ax.set_xticks(x); ax.set_xticklabels([i.replace("WELCH_T4_", "") for i in v.id], fontsize=8); ax.set_xlabel("calibration point (16)"); ax.set_ylabel("log10 reduction")
ax.set_title(f"{int(v.pred_at_cap7.sum())} of {len(v)} predictions sit at the cap: weak evidence"); ax.legend(frameon=False, fontsize=7.5, loc="upper center", bbox_to_anchor=(.5, -.28), ncol=1)
fig.text(.01, .005, "Source: results/tables/V1b_calibration_informativeness.csv (n = 16).", fontsize=7, color=GREY)
fig.tight_layout(rect=(0, .03, 1, 1)); fig.savefig(FIG / "G3_calibration_cap.png", dpi=130); plt.close(fig)

# G4 leave-one-detergent-out
w = pd.read_csv(T / "V2b_patterson_leave_one_detergent_out.csv")
fig, ax = plt.subplots(figsize=(7.2, 3.4)); x = np.arange(len(w)); bw = .26
ax.bar(x - bw, 100 * w.prior_frac_correct, bw, color=GREY, label="prior (before calibration)")
ax.bar(x, 100 * w.calibrated_all_welch_frac_correct, bw, color=BLUE, label="calibrated on all 16")
ax.bar(x + bw, 100 * w.calibrated_without_this_detergent_frac_correct, bw, color=GREEN, label="calibrated without this detergent")
for i, val in enumerate(w.calibrated_without_this_detergent_frac_correct): ax.text(i + bw, 100 * val + 2, f"{100*val:.0f}", ha="center", fontsize=8)
ax.set_xticks(x); ax.set_xticklabels(w.detergent); ax.set_ylim(0, 118); ax.set_ylabel("% of draws classifying correctly")
ax.set_title("Tween 20 is the one the model gets wrong when held out"); ax.legend(frameon=False, fontsize=7.5, ncol=3, loc="upper center", bbox_to_anchor=(.5, -.18))
fig.text(.01, .005, "Source: results/tables/V2b_patterson_leave_one_detergent_out.csv (4 replicate points).", fontsize=7, color=GREY)
fig.tight_layout(rect=(0, .03, 1, 1)); fig.savefig(FIG / "G4_leave_one_out.png", dpi=130); plt.close(fig)

# G5 SDS plus nonionic partner (low dose)
u = pd.read_csv(T / "U1_anionic_nonionic_partner.csv")
lab = {"100%": "anionic alone", "50%": "anionic + nonionic\n(equal parts)", "25%": "anionic + nonionic\n(mostly nonionic)"}
fig, ax = plt.subplots(figsize=(7.2, 3.5)); x = np.arange(len(u)); bw = .26
for j, (c, nm, cl) in enumerate([("capsid_integrity", "capsid intact", BLUE), ("host_lysis", "host lysis", GREEN), ("env_integrity", "envelope intact", ORANGE)]):
    ax.bar(x + (j - 1) * bw, u[c], bw, color=cl, label=nm)
ax.set_xticks(x); ax.set_xticklabels([lab[s] for s in u.anionic_share_with_nonionic_partner]); ax.set_ylim(0, 1.15); ax.set_ylabel("model score (0-1)")
ax.set_title("A nonionic partner protects the capsid, not the envelope"); ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(.5, -.2))
fig.text(.01, .005, "Source: results/tables/U1_anionic_nonionic_partner.csv (one low dose, mid-range parameters; direction only).", fontsize=7, color=GREY)
fig.tight_layout(rect=(0, .03, 1, 1)); fig.savefig(FIG / "G5_sds_partner.png", dpi=130); plt.close(fig)
# G6 lipid load optimum
u2 = pd.read_csv(T / "U2_lipid_load_score.csv")
fig, ax = plt.subplots(figsize=(7.2, 3.3))
ax.plot(u2.host_lipid_load_model_units, u2.lysis, "o-", color=GREEN, label="host lysis"); ax.plot(u2.host_lipid_load_model_units, u2.keep, "s-", color=ORANGE, label="preserved")
ax.plot(u2.host_lipid_load_model_units, u2.best_min_score, "^--", color=INK, label="best min(lysis, preserved)")
ax.set_xscale("log", base=2); ax.set_xticks(u2.host_lipid_load_model_units); ax.set_xticklabels([f"{x:g}" for x in u2.host_lipid_load_model_units]); ax.set_ylim(.6, .85)
ax.set_xlabel("host lipid load (model units)"); ax.set_ylabel("model score (0-1)"); ax.set_title("Optimum score barely moves with lipid load"); ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(.5, -.25))
fig.text(.01, .005, "Source: results/tables/U2_lipid_load_score.csv (n = 6 loads).", fontsize=7, color=GREY)
fig.tight_layout(rect=(0, .03, 1, 1)); fig.savefig(FIG / "G6_lipid_load.png", dpi=130); plt.close(fig)
print("wrote G1-G6")
