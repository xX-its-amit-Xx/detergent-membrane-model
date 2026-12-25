"""All figures from results/tables (and light model sweeps). Skips nothing; ~1 min."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from detmem.params import DET_IDS, midpoint_params, sample_params, take
from detmem.score import evaluate, ConditionBatch, kappa
from detmem.mixing import equilibrium, cmc_effective, beta_effective
from detmem.params import load_compositions
from detmem.api import concentration_sweep
from detmem import optimize as O
T = ROOT / "results" / "tables"; FIG = ROOT / "results" / "figures"; FIG.mkdir(parents=True, exist_ok=True); WK = ROOT / "results" / "work"
GREEN, ORANGE, BLUE, GREY, RED = "#2a9d8f", "#e9a23b", "#3a6ea5", "#9aa0a6", "#c8553d"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

# F1 Pareto
s = pd.read_csv(WK / "search_influenza_25C.csv")
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
for a, ps in zip(ax, ["prior", "calibrated"]):
    d = s[s.param_set == ps]
    sc = a.scatter(d.lysis_mean, d.keep_mean, c=d.n_components, cmap="viridis", s=7, alpha=.5)
    fr = d[d.pareto_mean].sort_values("lysis_mean")
    a.plot(fr.lysis_mean, fr.keep_mean, color=RED, lw=1.8, label="Pareto front")
    sing = d[d.n_components == 1]
    for det in DET_IDS:
        ss = sing[sing["f_" + det] > .99]
        a.plot(ss.sort_values("total_mM").lysis_mean, ss.sort_values("total_mM").keep_mean, lw=.7, color=GREY)
    for det in ("triton", "tween20", "sds", "digitonin"):
        ss = sing[sing["f_" + det] > .99].sort_values("total_mM")
        k = (ss.lysis_mean - .5).abs().idxmin(); a.annotate(det, (ss.loc[k, "lysis_mean"], ss.loc[k, "keep_mean"]), fontsize=7, color="k")
    a.set_title(f"{ps} parameter draws (mean over {96 if ps=='prior' else 96} draws)"); a.set_xlabel("host lysis (mean)")
    a.axhline(.8, ls=":", c=GREY); a.axvline(.9, ls=":", c=GREY)
ax[0].set_ylabel("preservation = min(envelope, capsid) (mean)"); ax[0].legend()
plt.colorbar(sc, ax=ax, label="components in mixture", fraction=.03)
plt.savefig(FIG / "F1_pareto_influenza_25C.png", dpi=130, bbox_inches="tight"); plt.close()

# F2 scenarios
fig, ax = plt.subplots(figsize=(6.6, 4.6))
cols = {"influenza_25C": GREEN, "influenza_4C": BLUE, "influenza_37C": ORANGE, "hiv_vs_wholecell_25C": RED, "no_enrichment_25C": GREY, "capsid_only_25C": "k"}
for sc, col in cols.items():
    f = WK / f"search_{sc}.csv"
    if not f.exists(): continue
    d = pd.read_csv(f); d = d[d.param_set == "calibrated"] if (d.param_set == "calibrated").any() else d
    fr = d[d.pareto_mean].sort_values("lysis_mean")
    ax.plot(fr.lysis_mean, fr.keep_mean, color=col, lw=1.8, label=sc)
ax.set_xlabel("host lysis (mean)"); ax.set_ylabel("preservation (mean)"); ax.legend(fontsize=7); ax.set_title("Pareto fronts by scenario (calibrated draws)")
plt.savefig(FIG / "F2_scenarios.png", dpi=130, bbox_inches="tight"); plt.close()

# F3 window: bands
Pc = sample_params(150, np.random.default_rng(5))
fig, axs = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True)
grid = np.logspace(0, 1.7, 22)
for a, (name, mix) in zip(axs, {"Triton X-100 alone": {"triton": 1}, "Tween 20 alone": {"tween20": 1}, "SDS alone": {"sds": 1}}.items()):
    rows = []
    for c in grid:
        C = np.tile(np.array([mix.get(i, 0) for i in DET_IDS]) * c, (150, 1))
        r = evaluate(ConditionBatch.make(C, 25, .15), Pc)
        rows.append((np.percentile(r["host_lysis"], [10, 50, 90]), np.percentile(r["env_integrity"], [10, 50, 90]), np.percentile(r["capsid_integrity"], [50])))
    L = np.array([x[0] for x in rows]); E = np.array([x[1] for x in rows]); K = np.array([x[2] for x in rows])
    a.fill_between(grid, L[:, 0], L[:, 2], color=GREEN, alpha=.25); a.plot(grid, L[:, 1], color=GREEN, label="host lysis")
    a.fill_between(grid, E[:, 0], E[:, 2], color=ORANGE, alpha=.25); a.plot(grid, E[:, 1], color=ORANGE, label="envelope intact")
    a.plot(grid, K[:, 0], color=BLUE, ls="--", label="capsid intact (median)")
    a.set_xscale("log"); a.set_title(name); a.set_xlabel("total detergent (mM)")
axs[0].set_ylabel("fraction"); axs[0].legend(fontsize=7)
plt.savefig(FIG / "F3_window.png", dpi=130, bbox_inches="tight"); plt.close()

# F4 three-stage
P0 = midpoint_params()
fig, ax = plt.subplots(figsize=(6, 4))
for L in (0.5, 2.0, 8.0):
    P = {k: (v.copy() if hasattr(v, "copy") else v) for k, v in P0.items()}; P["L_host_mM"] = np.array([L])
    cs = np.logspace(-1, 2, 60); out = []
    for c in cs:
        C = np.zeros((1, len(DET_IDS))); C[0, DET_IDS.index("triton")] = c
        r = evaluate(ConditionBatch.make(C, 37, .15), P, env_name="no_enrichment")
        out.append((r["R_pool"][0], r["host_lysis"][0], r["z_host"][0]))
    out = np.array(out); ax.plot(out[:, 0], out[:, 1], label=f"lipid {L} mM")
ax.set_xscale("log"); ax.set_xlabel("effective detergent : lipid ratio R (mol/mol)"); ax.set_ylabel("host membrane damage")
ax.set_title("Three stages: leakage, coexistence, solubilised"); ax.legend()
plt.savefig(FIG / "F4_three_stage.png", dpi=130, bbox_inches="tight"); plt.close()

# F5 mixed micelle CMC vs composition
fig, ax = plt.subplots(figsize=(6, 4))
cmc = np.array([[8e-3 * 0.35, 0.24e-3]])  # SDS in ~0.15 M salt, Triton
for b, col in ((0, GREY), (-2.2, GREEN), (-4, RED)):
    xs = np.linspace(0.02, 0.98, 25); cm = []
    for a_ in xs:
        lo, hi = 1e-6, 5e-2
        for _ in range(50):
            mid = np.sqrt(lo * hi)
            r = equilibrium(np.array([[a_ * mid, (1 - a_) * mid]]), cmc, np.array([[[0, b], [b, 0]]]), np.ones((1, 2)))
            if r["micellar"][0]: hi = mid
            else: lo = mid
        cm.append(mid * 1e3)
    ax.plot(xs, cm, color=col, label=f"beta = {b}")
ax.set_yscale("log"); ax.set_xlabel("mole fraction SDS in the mixture"); ax.set_ylabel("mixed CMC (mM)")
ax.set_title("Mixed micelles form sooner than ideal when beta < 0"); ax.legend()
plt.savefig(FIG / "F5_mixed_micelle.png", dpi=130, bbox_inches="tight"); plt.close()

# F6 kappa ratio vs T
comp = load_compositions(); h = tuple(comp.loc["mdck_apical", ["x_chol", "x_sm"]]); e = tuple(comp.loc["influenza_virion", ["x_chol", "x_sm"]])
Ts = np.linspace(4, 45, 40); fig, ax = plt.subplots(figsize=(6, 4))
for det, col in (("triton", GREEN), ("tween20", BLUE), ("sds", ORANGE), ("digitonin", RED)):
    j = DET_IDS.index(det); rat = []
    for t in Ts:
        P = midpoint_params(); P["steric"] = np.ones_like(P["steric"])
        ke = kappa(P, np.array([t]), e, h, env=True)[0, j]; kh = kappa(P, np.array([t]), h, h, env=False)[0, j]
        rat.append(ke / kh)
    ax.plot(Ts, rat, color=col, label=det)
ax.axhline(1, color=GREY, ls=":"); ax.set_xlabel("temperature (C)"); ax.set_ylabel("envelope resistance / host resistance (kappa ratio)")
ax.set_title("Influenza envelope vs MDCK apical membrane (mid-range parameters)"); ax.legend()
plt.savefig(FIG / "F6_kappa_ratio.png", dpi=130, bbox_inches="tight"); plt.close()

# F7 Sobol
for sc in ("influenza_25C",):
    f = T / f"sobol_family_{sc}.csv"
    if f.exists():
        g = pd.read_csv(f); cases = g.case.unique()
        fig, axs = plt.subplots(1, len(cases), figsize=(4.2 * len(cases), 3.8), sharex=True)
        for a, cs in zip(np.atleast_1d(axs), cases):
            d = g[g.case == cs].sort_values("ST")
            a.barh(d.family, d.ST, color=GREEN, label="total"); a.barh(d.family, d.S1, color=BLUE, label="first-order")
            a.set_title(cs, fontsize=9)
        np.atleast_1d(axs)[0].legend(fontsize=7); plt.tight_layout(); plt.savefig(FIG / "F7_sobol.png", dpi=130); plt.close()
print("figures done")
