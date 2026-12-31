import sys
from pathlib import Path
import numpy as np
import pytest
from scipy.optimize import brentq
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from detmem.mixing import equilibrium, cmc_effective, ln_activity, mixed_cmc_ideal
from detmem.params import (sample_params, midpoint_params, params_from_unit, param_labels, DET_IDS, subset, load_detergents)
from detmem.score import evaluate, ConditionBatch, kappa
from detmem.optimize import pareto_mask, structured_candidates
from detmem.sensitivity import sobol_indices
from detmem import geometry as G


def conc(frac, tot):
    return np.array([[frac.get(i, 0.0) * tot for i in DET_IDS]])


def test_rubingh_binary_cmc_matches_independent_root():
    a, c1, c2, b = 0.5, 8e-3, 0.24e-3, -4.0
    def g(x1):
        C = x1 * c1 * np.exp(b * (1 - x1) ** 2) / a
        return np.log((1 - a) * C / ((1 - x1) * c2)) - b * x1 ** 2
    x1 = brentq(g, 1e-6, 1 - 1e-6); Cstar = x1 * c1 * np.exp(b * (1 - x1) ** 2) / a
    cmc = np.array([[c1, c2]]); beta = np.array([[[0, b], [b, 0]]])
    def micellar(t):
        r = equilibrium(np.array([[t * a, t * (1 - a)]]), cmc, beta, np.ones((1, 2)), n_outer=30)
        return 1.0 if r["micellar"][0] else -1.0
    t_star = brentq(micellar, Cstar * 0.5, Cstar * 2, xtol=1e-9)
    assert abs(t_star / Cstar - 1) < 0.01


def test_ideal_mixing_gives_clint_law():
    cmc = np.array([[8e-3, 0.24e-3, 5e-3]]); alpha = np.array([0.2, 0.5, 0.3])
    star = mixed_cmc_ideal(alpha, cmc[0])
    beta = np.zeros((1, 3, 3))
    below = equilibrium((alpha * star * 0.97)[None], cmc, beta, np.ones((1, 3)))
    above = equilibrium((alpha * star * 1.03)[None], cmc, beta, np.ones((1, 3)))
    assert not below["micellar"][0] and above["micellar"][0]


def test_mass_balance_and_monomer_cap():
    P = midpoint_params()
    cmc = cmc_effective(P["cmc0_M"], P["salt_B"], P["cT"], np.array([25.0]), np.array([0.15]))
    C = conc({"triton": .5, "tween20": .3, "sds": .2}, 20.0) * 1e-3
    B = np.full((1, len(DET_IDS)), 1.7)
    from detmem.mixing import beta_effective
    beta = beta_effective(P["beta0"], P["ionic"], np.array([0.15]), P["beta_salt_half_M"])
    r = equilibrium(C, cmc, beta, B)
    assert r["micellar"][0]
    resid = C - (B * r["w"] + r["M"][:, None] * r["x"])
    assert np.abs(resid).max() < 1e-9 * C.max() + 1e-12
    assert np.all(r["w"] <= C + 1e-15)


def test_salt_lowers_ionic_cmc_not_nonionic():
    P = midpoint_params()
    c0 = cmc_effective(P["cmc0_M"], P["salt_B"], P["cT"], np.array([25.0]), np.array([0.0]))
    c1 = cmc_effective(P["cmc0_M"], P["salt_B"], P["cT"], np.array([25.0]), np.array([0.15]))
    ratio = (c1 / c0)[0]
    assert ratio[DET_IDS.index("sds")] < 0.35
    assert ratio[DET_IDS.index("triton")] > 0.9


def test_host_lysis_monotone_in_concentration_for_triton():
    P = midpoint_params()
    ys = [evaluate(ConditionBatch.make(conc({"triton": 1.0}, t), 25, .15), P)["host_lysis"][0] for t in np.logspace(-1, 2, 25)]
    assert np.all(np.diff(ys) > -1e-6) and ys[0] < 0.1 and ys[-1] > 0.99


def test_envelope_more_resistant_for_triton_less_for_digitonin():
    P = midpoint_params()
    from detmem.params import load_compositions
    comp = load_compositions()
    h = tuple(comp.loc["mdck_apical", ["x_chol", "x_sm"]]); e = tuple(comp.loc["influenza_virion", ["x_chol", "x_sm"]])
    k_e = kappa(P, np.array([25.0]), e, h, env=True)[0]; k_h = kappa(P, np.array([25.0]), h, h, env=False)[0]
    assert k_e[DET_IDS.index("triton")] > k_h[DET_IDS.index("triton")]
    P2 = dict(P); P2["nu_env"] = np.array([1.0])
    k_e2 = kappa(P2, np.array([25.0]), e, h, env=True)[0]
    assert k_e2[DET_IDS.index("digitonin")] < k_h[DET_IDS.index("digitonin")]  # cholesterol-complexing: envelope MORE sensitive


def test_capsid_spared_by_nonionics_hit_by_sds():
    P = midpoint_params()
    big = evaluate(ConditionBatch.make(conc({"triton": 1.0}, 100.0), 25, .15), P)
    assert big["capsid_integrity"][0] > 0.999
    sds = evaluate(ConditionBatch.make(conc({"sds": 1.0}, 20.0), 25, .15), P)
    assert sds["capsid_integrity"][0] < 0.5


def test_no_enrichment_control_removes_composition_term_only():
    P = midpoint_params(); P["nu_env"] = np.array([1.0])
    C = conc({"triton": 1.0}, 8.0)
    r = evaluate(ConditionBatch.make(C, 25, .15), P, env_name="no_enrichment")
    assert abs(r["host_lysis"][0] - (1 - r["env_integrity"][0])) < 1e-9


def test_sobol_recovers_ishigami():
    def f(U):
        X = -np.pi + 2 * np.pi * U
        return np.sin(X[:, 0]) + 7 * np.sin(X[:, 1]) ** 2 + 0.1 * X[:, 2] ** 4 * np.sin(X[:, 0])
    S1, ST, _ = sobol_indices(f, 3, n_base=1 << 14, seed=1)
    assert np.allclose(S1, [0.3139, 0.4424, 0.0], atol=0.03)
    assert np.allclose(ST, [0.5576, 0.4424, 0.2437], atol=0.04)


def test_pareto_mask():
    y = np.array([[1, 0], [0.5, 0.5], [0, 1], [0.4, 0.4], [0.9, 0.1]])
    assert list(pareto_mask(y)) == [True, True, True, False, True]


def test_parameter_sampling_ranges_and_unit_map():
    P = sample_params(500, np.random.default_rng(0))
    d = load_detergents()
    assert np.all(P["cmc0_M"] * 1e3 >= d.cmc_mM_lo.values - 1e-12) and np.all(P["cmc0_M"] * 1e3 <= d.cmc_mM_hi.values + 1e-12)
    assert np.allclose(P["beta0"], np.swapaxes(P["beta0"], 1, 2)) and np.all(P["rsol"] > P["rsat"])
    L = param_labels(DET_IDS)
    Q = params_from_unit(np.random.default_rng(0).random((7, len(L))))
    assert Q["beta0"].shape == (7, 10, 10)
    S = subset(P, ["triton", "sds"]); assert S["rsat"].shape == (500, 2) and S["beta0"].shape == (500, 2, 2)


def test_candidates_cover_singles_pairs_triples():
    c = structured_candidates(step=0.1, max_k=3)
    k = (c > 0).sum(1)
    assert (k == 1).sum() == 10 and (k == 2).sum() == 45 * 9 and (k == 3).sum() == 120 * 36
    assert np.allclose(c.sum(1), 1)


def test_geometry_tanford_and_davies():
    v, l = G.tanford_tail(12)
    P = G.packing_parameter(v, 0.6e2 / 1.0 * 0.01 * 100, l)  # a0 = 60 A^2
    assert 0.3 < float(P) < 0.5
    assert G.shape_class(0.2) == "spherical micelle"
    assert abs(G.davies_hlb(38.7, 12) - 40.0) < 0.1
    assert abs(G.griffin_hlb(418, 647) - 12.9) < 0.1


def test_validation_loader_units():
    from detmem.validation import load_welch, load_patterson
    w = load_welch(); assert len(w) == 16
    x = w[(w.det == "triton") & (w.concentration_value == 0.1)].conc_mM.iloc[0]
    assert abs(x - 1.646) < 0.01   # 0.1 % v/v * 1.065 g/mL / 647 g/mol
    assert len(load_patterson()) == 4


def test_determinism():
    a = evaluate(ConditionBatch.make(conc({"triton": 1.0}, 8.0), 25, .15), sample_params(5, np.random.default_rng(3)))
    b = evaluate(ConditionBatch.make(conc({"triton": 1.0}, 8.0), 25, .15), sample_params(5, np.random.default_rng(3)))
    assert np.array_equal(a["host_lysis"], b["host_lysis"])


def test_assay_priors_are_declared_and_tagged():
    import pandas as pd
    from detmem import validation as V
    a = pd.read_csv(ROOT / "data" / "priors" / "assay_priors.csv")
    assert a.origin.str.startswith("PRIOR-estimate").all()
    assert V.MEDIUM_RANGE["serum"] == (float(a.set_index("name").loc["sink_serum_mM", "lo"]), float(a.set_index("name").loc["sink_serum_mM", "hi"]))
    assert V.DENSITY["triton"] == 1.065


def test_c10_below_c50_and_cap_is_a_parameter():
    from detmem import validation as V
    P = sample_params(200, np.random.default_rng(3), ids=DET_IDS)
    c10 = V.c50_lysis(P, "triton", level=0.1); c50 = V.c50_lysis(P, "triton")
    ok = ~np.isnan(c10) & ~np.isnan(c50)
    assert ok.sum() > 100 and np.all(c10[ok] <= c50[ok] * 1.0001)
    w = V.load_welch().iloc[[2]]
    sinks = V.sink_draws(200, np.random.default_rng(1))
    lo = V.predict_lr(P, w, sinks, cap=7.0); hi = V.predict_lr(P, w, sinks, cap=12.0)
    assert lo.max() <= 7.0 + 1e-9 and hi.max() > 7.0

